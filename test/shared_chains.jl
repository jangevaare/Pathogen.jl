using Serialization

# A restart must also work between saved draws. The last retained history
# can predate the current state, the random stream and the adaptation clock.
function restart_from_disk(fit)
  mktemp() do _, checkpoint
    serialize(checkpoint, fit)
    seekstart(checkpoint)
    return deserialize(checkpoint)
  end
end

@testset "Restart between the retained draws on a graph" begin
  population = Population(DataFrame(id=1:2))
  for family in (ILM, TNILM)
    model = EpidemicModel(family, SIR, population, [:I, :S], (0, 4),
                           (infection=SourceRates(0.2, ones(2, 2)), removal=0.25))
    sim = simulate!(StableRNG(313), Simulation(model))
    @test sim isa Simulation{family}
    fit = MCMC(model)
    @test fit isa MCMC{family}
    start!(StableRNG(345), fit, 2)
    whole = deepcopy(fit)
    iterate!(fit, 4; save_every=0)
    fit = restart_from_disk(fit)
    iterate!(fit, 6; save_every=3, distributed=true)
    iterate!(whole, 10)
    for (mc, other) in zip(fit.markov_chains, whole.markov_chains)
      @test mc isa MarkovChain{family}
      @test mc.saved_sweeps == [0, 6, 9]
      @test mc.log_posterior == other.log_posterior[[1, 7, 10]]
      @test mc.current.history.events == other.current.history.events
      @test mc.current.sources == other.current.sources
      @test mc.current.score == other.current.score
      @test mc.current.parameters == other.current.parameters
      @test rand(copy(mc.chain_rng)) == rand(copy(other.chain_rng))
      @test sum(replay(fit, mc)) ≈ last(mc.log_posterior)
      @test isempty(Pathogen._checkpoint(mc).draws)
    end
    @test history_draws(fit, 1; burnin=1).sweep == [6, 9, 6, 9]
    @test_throws ArgumentError iterate!(fit, 1; save_every=-1)
  end
end

@testset "Threaded chains resume in order and keep each stream" begin
  pop = Population(DataFrame(id=1:3))
  model = TNILM(pop,SI(SourceRates(0.2,ones(3,3)));initial=[:I,:S,:S],window=(0.,4.))
  cases = CaseReports([nothing,1.,2.];delay=(0.,0.5))
  problem = InferenceProblem(model;constraints=cases)
  plan = sampling_plan(problem,Schedule(CaseTimeSweep()),InfectionDate(2),InfectedBy(3,2))
  fit = infer(StableRNG(548),problem,plan;chains=3,warmup=3,sweeps=8,threaded=true)
  reference = infer(StableRNG(548),problem,plan;chains=3,warmup=3,sweeps=8)
  @test isequal(question_draws(fit),question_draws(reference))

  # Change execution mode in the middle of a thinned run.
  iterate!(fit,3,plan;save_every=2)
  # More updates than the progress channel holds. The progress reader
  # must drain the channel even with a single Julia compute thread.
  redirect_stderr(devnull) do
    iterate!(fit,12,plan;save_every=2,threaded=true,progress=true)
  end
  iterate!(reference,15,plan;save_every=2)
  lhs = question_draws!(fit,5,plan;every=2,threaded=true)
  rhs = question_draws!(reference,5,plan;every=2)
  @test isequal(lhs,rhs)
  for (a,b) in zip(fit.markov_chains,reference.markov_chains)
    @test a.saved_sweeps == b.saved_sweeps
    @test all(x.history.events == y.history.events && x.sources == y.sources &&
              x.score == y.score for (x,y) in zip(a.draws,b.draws))
    @test a.current.history.events == b.current.history.events
    @test rand(copy(a.chain_rng)) == rand(copy(b.chain_rng))
  end

  # A failure must finish all submitted work and leave the fit untouched.
  fail = CustomQuestion("failing answer",d -> error("No answer"))
  bad = sampling_plan(problem,Schedule(CaseTimeSweep()),fail)
  @test_throws CompositeException question_draws!(fit,2,bad;threaded=true)
  @test all(a.iterations == b.iterations && rand(copy(a.chain_rng)) == rand(copy(b.chain_rng))
            for (a,b) in zip(fit.markov_chains,reference.markov_chains))
  @test_throws ArgumentError iterate!(fit,2,plan;distributed=true,threaded=true)
  @test_throws ArgumentError start!(StableRNG(549),MCMC(problem),2;distributed=true,threaded=true)
  @test_throws ArgumentError infer(StableRNG(550),problem,plan;distributed=true,threaded=true)

  # A single local chain still takes its RNG from the caller.
  one = start!(StableRNG(551),MCMC(problem))
  other = deepcopy(one)
  stream = StableRNG(552)
  serial = copy(stream)
  iterate!(stream,one,5,plan;threaded=true)
  iterate!(serial,other,5,plan)
  @test rand(stream) == rand(serial)
  @test isequal(question_draws(one,plan),question_draws(other,plan))
end
