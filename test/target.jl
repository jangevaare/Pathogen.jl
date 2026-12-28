# Two sampled people with one uncertain link. With independent origins the
# sites have probability 1/16. A common parent multiplies that probability
# by 1-exp(-clock*(5-2t)) for the two different bases.
function powered_fixture(; free_date=false, estimate=false, constrained=false)
  samples = [SequenceSample(1, 1, 2.0, DNASeq("A")), SequenceSample(2, 2, 3.0, DNASeq("C"))]
  genetics = GeneticData(p -> JC69(p.clock), samples)
  model = EpidemicModel(PhyloILM, SI, Population(DataFrame(id=1:2)), [:I, :S], (0, 4),
                        (infection=SourceRates(0.5, ones(2,2)),); genetics=genetics)
  h = History(model.graph, model.initial, model.window, [Event(42, 2, :infection, 1.5)])
  p = (clock=0.25,)
  priors = estimate ? (clock=Gamma(2,0.2),) : NamedTuple()
  windows = constrained ? [EventWindow(2,:infection,0.5,1.95)] : EventWindow[]
  fit = MCMC(model; fixed_paths=free_date ? Dict(1=>Event[]) : h, parameters=p, priors=priors, constraints=windows,
             substitution_parameters=keys(priors))
  child = EpisodeID(2,42)
  external = [Transmission(child,nothing)]
  local_parent = [Transmission(child,EpisodeID(1,0))]
  return fit, h, external, local_parent
end

@testset "Powers affect sequence evidence once and preserve raw scores" begin
  for beta in (-1, Inf, 1.01, NaN)
    @test_throws ArgumentError GeneticTarget(beta)
  end
  score = HistoryScore(-2, -0.5, 2, 3, -4)
  @test logtarget(GeneticTarget(), score) == sum(score)
  @test logtarget(GeneticTarget(0.25), score) == 1.5
  @test logtarget(GeneticTarget(0), HistoryScore(0,0,0,0,-Inf)) == -Inf

  fit, h, external, internal = powered_fixture(estimate=true)
  m, p = fit.problem.model, fit.problem.parameters
  rng = StableRNG(631)
  start!(rng,fit;history=h,sources=internal)
  d = first(fit.markov_chains).current
  x = replay(m,h,p;sources=external,priors=fit.problem.priors)
  @test x.genetic ≈ -log(16)
  @test d.score.genetic ≈ x.genetic + log(-expm1(-0.5))
  logs = Pathogen._source_logs(m,m.rates.infection,p,h.initial,zeros(Int,2),2,1)
  for beta in (0.0,0.3,1.0)
    target = GeneticTarget(beta)
    problem = Pathogen._with_target(fit.problem,target)
    for input in (problem, MCMC(problem))
      @test logtarget(input,d.state) ≈ logtarget(problem,d.components)
      @test logtarget(input,d) ≈ logtarget(problem,d.components)
      @test logtarget(input,d.components) ≈ logtarget(target,d.score)
      @test logtarget(input,d.components; target=GeneticTarget()) ≈ sum(d.components)
      @test logtarget(input,d; components=true).components == d.components
      @test logtarget(input,d.state; target=GeneticTarget()) ≈ sum(d.components)
    end
    # The saved score table follows the same power as a fresh evaluation.
    powered = start!(StableRNG(27),MCMC(problem);history=h,sources=internal)
    table = target_draws(powered;burnin=0)
    @test only(table.posterior) ≈ logtarget(problem,d.state)
    @test only(table.genetic) ≈ d.score.genetic
    @test only(target_draws(powered;burnin=0,target=GeneticTarget()).posterior) ≈ sum(d.score)
    @test Pathogen._with_rate_cache(problem).target === target
    odds = 2 * (-expm1(-0.5))^beta
    unknown = EpidemicState(h; parameters=p)
    joint = logtarget(target, x)
    exact = joint + log1p(odds)
    @test logtarget(fit, unknown; integrate_sources=:all, target=target) ≈ exact
    @test logtarget(fit, d; integrate_sources=[EpisodeID(2,42)], target=target) ≈ exact
    @test logtarget(fit, d; target=target) ≈ logtarget(target, d.score)
    @test_throws ArgumentError logtarget(fit, unknown; integrate_sources=:all, max_assignments=1)
    @test logtarget(problem,d.score)-logtarget(problem,x) ≈ log(odds)
    weights = Pathogen._genetic_source_logs(m,h,p,internal,internal[1].child,logs,nothing,target)
    @test exp(Dict(weights)[nothing]) ≈ 1/(1+odds)
    work = LikelihoodWorkspace(m)
    a, change = Pathogen._joint_edit(work,problem,d,h,external)
    @test change ≈ -log(odds)
    @test change ≈ logtarget(problem,a.state) - logtarget(problem,d.state)
    @test logtarget(problem,unknown; integrate_sources=:all) ≈ exact
    @test a.score ≈ x
    # An external sampler sees the same conditional. Its last density
    # evaluation may be different from the point it returns.
    function probe(rng, density, current)
      for y in (current[1], 0.7, 0.3)
        full = replay(m,h,(clock=y,);sources=internal,priors=problem.priors)
        @test density([y]) ≈ logtarget(target,full)
      end
      return current
    end
    kept = apply_move(rng,UpdateParameters(probe),problem,d,work)
    @test kept.parameters == p
    @test replay(fit,kept) ≈ kept.score
    for _ in 1:5
      kept = apply_move(rng,ResampleSources(),problem,kept,work)
      @test kept.score ≈ replay(fit,kept)
    end
  end
end

struct OriginEndpointRNG <: AbstractRNG
  u::Float64
end
Random.rand(rng::OriginEndpointRNG) = rng.u

@testset "A zero random variate cannot select an impossible parent" begin
  # Parent 1 and the child have incompatible bases at the exact split.
  seq = [SequenceSample(1,1,1.,DNASeq("A")), SequenceSample(2,3,1.,DNASeq("C"))]
  m = EpidemicModel(PhyloILM, SI, Population(DataFrame(id=1:3)), [:I,:I,:S], (0,2),
                    (infection=SourceRates(0.,ones(3,3)),); genetics=GeneticData(JC69(0.2),seq))
  h = History(m.graph,m.initial,m.window,[Event(6,3,:infection,1.)])
  fit = MCMC(m;fixed_paths=h)
  links = [Transmission(EpisodeID(3,6),EpisodeID(2,0))]
  d = HistoryDraw(h,NamedTuple(),links,replay(m,h;sources=links))
  @test isfinite(d.score.genetic)
  @test source_probabilities(m,h;sources=links)[EpisodeID(3,6)][EpisodeID(1,0)] == 0
  child = EpisodeID(3,6)
  impossible = EpidemicState(h; transmissions=[Transmission(child,EpisodeID(1,0))])
  for power in (0.,0.5,1.)
    target = GeneticTarget(power)
    @test logtarget(fit,impossible; target=target) == -Inf
    # Two unit hazards act until time 1. Only parent 2 is possible,
    # leaving two independent samples even at sequence power zero.
    expected = -2. - power * log(16.)
    @test logtarget(fit,impossible; integrate_sources=[child],target=target) ≈ expected
    @test logtarget(fit,EpidemicState(h); integrate_sources=:all,target=target) ≈ expected
    p = Pathogen._with_target(fit.problem,target)
    for u in (0.,prevfloat(1.))
      @test apply_move(OriginEndpointRNG(u),ResampleSources(3),p,d,LikelihoodWorkspace(m)) === d
    end
  end
  @test first(Pathogen._draw_origin(OriginEndpointRNG(0.), [1 => -Inf, 2 => 0.0])) == 2
  rounded = [1 => log(prevfloat(1.)), 2 => -Inf]
  @test first(Pathogen._draw_origin(OriginEndpointRNG(prevfloat(1.)),rounded)) == 1
end
