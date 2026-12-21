# Two sampled people with one uncertain link. With independent origins the
# sites have probability 1/16. A common parent multiplies that probability
# by 1-exp(-clock*(5-2t)) for the two different bases.
function powered_fixture(; hidden=Int[], estimate=false, constrained=false)
  samples = [SequenceSample(1, 1, 2.0, DNASeq("A")), SequenceSample(2, 2, 3.0, DNASeq("C"))]
  genetics = GeneticData(p -> JC69(p.clock), samples)
  model = EpidemicModel(PhyloILM, SI, Population(DataFrame(id=1:2)), [:I, :S], (0, 4),
                        (infection=SourceRates(0.5, ones(2,2)),); genetics=genetics)
  h = History(model.graph, model.initial, model.window, [Event(42, 2, :infection, 1.5)])
  p = (clock=0.25,)
  priors = estimate ? (clock=Gamma(2,0.2),) : NamedTuple()
  windows = constrained ? [EventWindow(2,:infection,0.5,1.95)] : EventWindow[]
  fit = MCMC(model; hidden=hidden, parameters=p, priors=priors, constraints=windows,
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
    @test Pathogen._with_rate_cache(problem).target === target
    odds = 2 * (-expm1(-0.5))^beta
    @test logtarget(problem,d.score)-logtarget(problem,x) ≈ log(odds)
    weights = Pathogen._genetic_source_logs(m,h,p,internal,internal[1].child,logs,nothing,target)
    @test exp(Dict(weights)[nothing]) ≈ 1/(1+odds)
    work = LikelihoodWorkspace(m)
    a, change = Pathogen._joint_edit(work,problem,d,h,external)
    @test change ≈ -log(odds)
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
