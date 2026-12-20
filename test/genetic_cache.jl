function genetic_cache_fixture(nsites; root=:independent)
  graph = DiseaseGraph(:SIS)
  initial = [:I, :I, :S, :S, :S, :S, :S, :S, :I]
  window = (0.0, 7.0)
  rates = (acquire=SourceRates(0.2, fill(0.15, 9, 9)), recover=0.25)
  h = History(graph, initial, window, [
    Event(13, 3, :acquire, 1.0), Event(16, 6, :acquire, 1.5), Event(14, 4, :acquire, 2.0),
    Event(15, 5, :acquire, 3.0), Event(17, 7, :acquire, 3.5), Event(20, 3, :recover, 4.0),
    Event(21, 3, :acquire, 4.5), Event(18, 8, :acquire, 5.25)])
  links = [
    Transmission(EpisodeID(3, 13), EpisodeID(1, 0)),
    Transmission(EpisodeID(6, 16), EpisodeID(2, 0)),
    Transmission(EpisodeID(4, 14), EpisodeID(3, 13)),
    Transmission(EpisodeID(5, 15), EpisodeID(4, 14)),
    Transmission(EpisodeID(7, 17), EpisodeID(3, 13)),
    Transmission(EpisodeID(3, 21), EpisodeID(2, 0)),
    Transmission(EpisodeID(8, 18), EpisodeID(7, 17))]
  rng = StableRNG(71)
  sequence() = DNASeq(String(rand(rng, ['A', 'C', 'G', 'T', 'N'], nsites)))
  samples = [SequenceSample(id, person, time, sequence()) for (id, person, time) in
             ((61, 6, 4.0), (46, 4, 5.1), (32, 3, 4.75), (8, 5, 6.0),
              (11, 1, 2.0), (71, 7, 6.5), (92, 9, 6.9), (42, 4, 3.25))]
  clock(p) = F81(p.rate, 0.35, 0.15, 0.3, 0.2)
  function model(rows=samples, substitution=clock)
    return EpidemicModel(PhyloILM, graph, Population(DataFrame(id=1:9)),
                         initial, window, rates; genetics=GeneticData(substitution, rows; root=root))
  end
  return model, h, links, samples
end

function cached_genetic_score(cache, model, history, parameters, links)
  cached = Pathogen._genetic_score(model, history, parameters, links, cache)
  @test isapprox(cached, replay(model, history, parameters; sources=links).genetic; rtol=1e-13)
  return cached
end

function reused_partial_count(old, new)
  matrices = IdDict(node.values => true for node in old.nodes)
  return count(node -> haskey(matrices, node.values), new.nodes)
end

@testset "Conditional likelihoods across dated forests" begin
  for root in (:independent, -0.5)
    model, h, links, samples = genetic_cache_fixture(512; root=root)
    m, p, cache = model(), (rate=0.3,), Pathogen._GeneticCache()
    base = cached_genetic_score(cache, m, h, p, links)
    Pathogen._finish_genetic_proposal!(cache, true)
    accepted = cache.accepted
    affected = accepted.components[8]
    root_values = copy(affected.nodes[1].values)

    # The unsampled first episode of person 3 connects several samples.
    # Moving it past another acquisition changes the emitted node numbers.
    shifted = retime(h, 13, 1.75)
    @test cached_genetic_score(cache, m, shifted, p, links) != base
    candidate = cache.proposed.components[8]
    @test 0 < reused_partial_count(affected, candidate) < length(candidate.nodes)
    @test candidate.patterns === affected.patterns
    @test candidate.nodes[1].values !== affected.nodes[1].values
    Pathogen._finish_genetic_proposal!(cache, false)
    @test cache.accepted === accepted
    @test affected.nodes[1].values == root_values
    @test cache.proposed === nothing

    # Retime an unsampled leaf with no sampled descendants. All genetic
    # dependencies are unchanged, including each component's root score.
    @test cached_genetic_score(cache, m, retime(h, 18, 5.5), p, links) == base
    for (id, component) in cache.proposed.components
      @test reused_partial_count(accepted.components[id], component) == length(component.nodes)
    end
    Pathogen._finish_genetic_proposal!(cache, false)

    # Retain membership while switching a sampled episode's parent.
    alternate = copy(links)
    alternate[3] = Transmission(links[3].child, EpisodeID(1, 0))
    @test cached_genetic_score(cache, m, h, p, alternate) != base
    @test reused_partial_count(affected, cache.proposed.components[8]) > 0
    Pathogen._finish_genetic_proposal!(cache, true)
    @test cache.accepted !== accepted

    # Reattach a child to an independent introduction. In that mode both
    # affected alignments regroup their site patterns.
    alternate[3] = Transmission(links[3].child, EpisodeID(2, 0))
    cached_genetic_score(cache, m, h, p, alternate)
    if root === :independent
      @test cache.proposed.components[8].patterns !== cache.accepted.components[8].patterns
      @test cache.proposed.components[92].nodes[1].values === cache.accepted.components[92].nodes[1].values
    end
    Pathogen._finish_genetic_proposal!(cache, false)

    moved = [s.id == 46 ? SequenceSample(s.id, s.individual, 5.4, s.sequence) : s for s in samples]
    cached_genetic_score(cache, model(moved), h, p, links)
    @test cache.proposed.components[8].patterns === affected.patterns
    @test cache.proposed.components[8].nodes[1].values !== affected.nodes[1].values
    Pathogen._finish_genetic_proposal!(cache, false)

    # Move the recovery and reacquisition past an unchanged collection
    # date so sample 32 now belongs to person 3's first episode.
    recurrent = retime(retime(h, 21, 5.0), 20, 4.9)
    episodes = merge([part.episodes for part in genealogy(m, recurrent, links)]...)
    @test episodes[32] == EpisodeID(3, 13)
    cached_genetic_score(cache, m, recurrent, p, links)
    Pathogen._finish_genetic_proposal!(cache, false)
    # Sampling between episodes makes the entire proposal unsupported.
    incompatible = retime(h, 21, 5.0)
    @test cached_genetic_score(cache, m, incompatible, p, links) == -Inf
    @test cache.proposed === nothing
    Pathogen._finish_genetic_proposal!(cache, false)

    # The callback may change its rate, frequencies or concrete model.
    old = cache.accepted.components[8]
    alternate[3] = Transmission(links[3].child, EpisodeID(1, 0))
    for (q, candidate_model) in (((rate=0.9,), m),
                                  (p, model(samples, F81(0.3, 0.25, 0.25, 0.25, 0.25))),
                                  (p, model(samples, JC69(0.3))))
      cached_genetic_score(cache, candidate_model, h, q, alternate)
      @test reused_partial_count(old, cache.proposed.components[8]) == 0
      Pathogen._finish_genetic_proposal!(cache, false)
    end

    # GeneticData retains mutable sequence contents. Edit the original
    # matrix and reuse the cache to check that its snapshot is independent.
    data = m.genetics.sequences[46].data
    data[:, 1] .= data[1, 1] ? [false, true, false, false] : [true, false, false, false]
    changed = cached_genetic_score(cache, m, h, p, links)
    @test changed != base
    @test cache.proposed.components[8].patterns !== old.patterns
    @test reused_partial_count(old, cache.proposed.components[8]) == 0
  end
end

@testset "Cached likelihoods in the built-in moves" begin
  model, h, links, _ = genetic_cache_fixture(128)
  m, p = model(), (rate=0.3,)
  fit = MCMC(m; parameters=p, priors=(rate=Uniform(0.1, 0.6),))
  rng = StableRNG(63)
  start!(rng, fit; history=h, sources=links)
  mc = first(fit.markov_chains)
  work = LikelihoodWorkspace(m)
  independent = LikelihoodWorkspace(m)
  draw = mc.current
  # A fixed tape uses real edit scoring and deterministic acceptance
  # decisions. The rejected proposal must not replace the accepted frame.
  changed = retime(h, 13, 1.75)
  first_edit = Pathogen._accept_edit(rng, work, fit.problem, draw, changed, links, Inf)
  @test work.outcome === :accepted
  @test first_edit.score.genetic ≈ replay(fit, first_edit).genetic
  frame = work.genetics.accepted
  @test frame !== nothing
  @test Pathogen._accept_edit(rng, work, fit.problem, first_edit, h, links, -Inf) === first_edit
  @test work.outcome === :rejected
  @test work.genetics.accepted === frame
  @test work.genetics.proposed === nothing
  @test independent.genetics === nothing
  @test replay(m, h, p; sources=links, workspace=independent).genetic ≈ draw.score.genetic
  @test independent.genetics === nothing

  # The parameter callback's last probe need not be the returned value.
  function update(_, target, current)
    @test isfinite(target([0.41]))
    @test isfinite(target([0.51]))
    return current
  end
  updated = apply_move(rng, UpdateParameters(update), fit.problem, first_edit, work)
  @test updated.score.genetic ≈ replay(fit, updated).genetic
  @test work.genetics.accepted.model === F81(p.rate, 0.35, 0.15, 0.3, 0.2)

  iterate!(rng, fit, 12; moves=(ShiftEventTime(0.12), ResamplePath(),
                               ResampleSources(), UpdateParameters()))
  @test all(d -> d.score.genetic ≈ replay(fit, d).genetic, mc.draws)
  @test any(d -> d.sources != draw.sources, mc.draws)
  @test any(d -> d.parameters != p, mc.draws)
end

mutable struct GeneticCacheTestModel <: Pathogen.NASM
  rate::Float64
end
Pathogen.PhyloModels.P(model::GeneticCacheTestModel, t::Float64) = P(JC69(model.rate), t)
Pathogen.PhyloModels._π(model::GeneticCacheTestModel) = Pathogen.PhyloModels._π(JC69(model.rate))

# Custom members of a model family need only supply their own probabilities.
struct WrappedClock <: JC69 end
Pathogen.PhyloModels.P(::WrappedClock, t::Float64) = P(JC69(0.1), t)
Pathogen.PhyloModels._π(::WrappedClock) = Pathogen.PhyloModels._π(JC69(0.1))

@testset "Positive branch probabilities below the Float64 range" begin
  tree = Tree()
  addnode!(tree)
  Pathogen._append_tree_branch!(tree,1,0.0)
  Pathogen._append_tree_branch!(tree,1,1.e-300)
  sequences = NodeRNA(2 => RNASeq("A"), 3 => RNASeq("C"))
  part = (tree=tree,leaves=Dict(2=>2,3=>3))
  clock = JC69(1.e-100)
  # At the root P(A) = 1/4. For the other leaf P(C | A) is
  # (1 - exp(-rate*time))/4, indistinguishable from rate*time/4 here.
  expected = log(1.e-100) + log(1.e-300) - log(16.)
  @test Pathogen._sequence_loglikelihood(tree,clock,sequences) ≈ expected
  cache = Pathogen._GeneticCache()
  @test Pathogen._partial_genetic_score!(cache,[part],clock,sequences) ≈ expected
  @test P(Pathogen._BranchModel(WrappedClock()), 1.e-10) == P(WrappedClock(), 1.e-10)
end

@testset "Full genetic fallback and legacy sample dates" begin
  graph, initial, window = DiseaseGraph(SI), [:I, :S], (0.0, 3.0)
  acquisition = first(graph.transitions).name
  h = History(graph, initial, window, [Event(1, 2, acquisition, 1.0)])
  links = [Transmission(EpisodeID(2, 1), EpisodeID(1, 0))]
  rates = NamedTuple{(acquisition,)}((SourceRates(0.1, ones(2, 2)),))
  model(rows, substitution, root) = EpidemicModel(PhyloILM, graph, Population(DataFrame(id=1:2)),
    initial, window, rates; genetics=GeneticData(substitution, rows; root=root))

  # Precisely tied and almost tied observations use the same numerical
  # rules as full replay, including ambiguity and zero-length branches.
  for (date, base) in ((1.0, "C"), (1.0 + eps(), "C"), (1.0, "N"), (1.0, "A"))
    m = model([SequenceSample(1, 1, 1.0, RNASeq("A")), SequenceSample(2, 1, date, RNASeq(base))],
              JC69(0.3), :legacy)
    cached_genetic_score(Pathogen._GeneticCache(), m, h, NamedTuple(), links)
  end

  rows = [SequenceSample(1, 1, 0.0, DNASeq("ATAG")), SequenceSample(4, 2, 2.0, DNASeq("TCAN"))]
  m = model(rows, JC69(0.3), :independent)
  cache = Pathogen._GeneticCache(; bytes_per_frame=0)
  cached_genetic_score(cache, m, h, NamedTuple(), links)
  @test isempty(cache.proposed.components)

  custom = GeneticCacheTestModel(0.3)
  m = model(rows, custom, :independent)
  cache = Pathogen._GeneticCache()
  score = cached_genetic_score(cache, m, h, NamedTuple(), links)
  @test cache.proposed === nothing
  custom.rate = 0.4
  @test cached_genetic_score(cache, m, h, NamedTuple(), links) != score

  # Force tiny positive root probabilities below Float64's range by
  # observing distinct states across many very short branches.
  tree = Tree()
  addnode!(tree)
  leaves = Dict{Int,Int}()
  sequences = NodeDNA()
  for i in 1:160
    Pathogen._append_tree_branch!(tree, 1, 0.01)
    leaves[i] = i + 1
    sequences[i] = DNASeq(("AAAAA", "ACACC", "AGAGG", "ATATT")[mod1(i, 4)])
  end
  part = (tree=tree, leaves=leaves)
  data = Pathogen._leaf_sequences(part, sequences)
  reference = Pathogen._sequence_loglikelihood(tree, JC69(0.1), data)
  @test isfinite(reference)
  budget = 2 * 4 * sizeof(Float64) * (length(tree.nodes) + 1)
  @test isapprox(Pathogen._sequence_loglikelihood(tree, JC69(0.1), data; matrix_bytes=budget),
                 reference; rtol=1e-13)
  @test isapprox(Pathogen._partial_genetic_score!(cache, [part], JC69(0.1), sequences),
                 reference; rtol=1e-13)
  @test isempty(cache.proposed.components)
end

@testset "Full pruning in bounded blocks" begin
  tree = Tree()
  addnode!(tree)
  for distance in (0.2, 0.1, 0.3)
    Pathogen._append_tree_branch!(tree, 1, distance)
  end
  sequences = NodeRNA(2 => RNASeq("ACGUNACGUAC"), 3 => RNASeq("AGUGAAGUGAC"),
                      4 => RNASeq("ACNGAACNGAC"))
  substitution = F81(0.3, 0.35, 0.15, 0.3, 0.2)
  reference = Pathogen._sequence_loglikelihood(tree, substitution, sequences)
  @test isfinite(reference)
  # One-site blocks, several full blocks plus a short final block, and a
  # single block are all independent calculations on the same alignment.
  per_site = 4 * sizeof(Float64) * (length(tree.nodes) + 1)
  for sites in (0, 1, 2, 3, 5, 20)
    streaming = Pathogen._sequence_loglikelihood(tree, substitution, sequences; matrix_bytes=sites * per_site)
    @test isapprox(streaming, reference; rtol=1e-13)
  end

  # Repeated columns should still fit when each retained matrix has
  # room for just one distinct pattern. Use ambiguity codes as well.
  repeated = NodeRNA(2 => RNASeq("A"^128), 3 => RNASeq("N"^128), 4 => RNASeq("G"^128))
  leaves = Dict(k => k for k in keys(repeated))
  part = (tree=tree, leaves=leaves)
  cache = Pathogen._GeneticCache(; bytes_per_frame=per_site)
  single = NodeRNA(2 => RNASeq("A"), 3 => RNASeq("N"), 4 => RNASeq("G"))
  expected = 128 * Pathogen._sequence_loglikelihood(tree, substitution, single)
  Pathogen._start_genetic_proposal!(cache)
  @test Pathogen._partial_genetic_score!(cache, [part], substitution, repeated) ≈ expected
  patterns = cache.proposed.components[2].patterns
  @test patterns.representatives == [1]
  @test patterns.multiplicities == [128]
  @test Pathogen._sequence_loglikelihood(tree, substitution, repeated; matrix_bytes=0) ≈ expected
  @test Pathogen._genetic_patterns(patterns.ids, repeated, patterns, 1) === patterns
  @test Pathogen._genetic_patterns(patterns.ids, repeated, patterns, 0) === nothing
  Pathogen._finish_genetic_proposal!(cache, true)
  @test cache.accepted.components[2].patterns === patterns
  Pathogen._start_genetic_proposal!(cache)
  repeated[3] = RNASeq("N"^127 * "C")
  fresh = Pathogen._sequence_loglikelihood(tree, substitution, repeated)
  @test Pathogen._partial_genetic_score!(cache, [part], substitution, repeated) ≈ fresh
  @test isempty(cache.proposed.components)
  @test Pathogen._sequence_loglikelihood(tree, substitution, repeated; matrix_bytes=0) ≈ fresh

  empty_alignment = NodeRNA(id => RNASeq("") for id in keys(sequences))
  @test Pathogen._sequence_loglikelihood(tree, substitution, empty_alignment; matrix_bytes=0) == 0.0
  unequal = copy(sequences)
  unequal[3] = RNASeq("ACGU")
  @test_throws DimensionMismatch Pathogen._sequence_loglikelihood(tree, substitution, unequal; matrix_bytes=0)

  # An impossible site near the end of a batched alignment retains zero support.
  tied_tree = Tree()
  addnode!(tied_tree)
  Pathogen._append_tree_branch!(tied_tree, 1, 0.0)
  Pathogen._append_tree_branch!(tied_tree, 1, 0.0)
  contradicted = NodeDNA(2 => DNASeq("CCCCA"), 3 => DNASeq("CCCCC"))
  @test Pathogen._sequence_loglikelihood(tied_tree, JC69(0.1), contradicted; matrix_bytes=per_site) == -Inf
end

@testset "Partial likelihoods in one-pass inference" begin
  pop = Population(DataFrame(id=1:3))
  initial = [State_I, State_S, State_S]
  alignment = Union{Nothing,RNASeq}[RNASeq(repeat("ACGU", 24)),
    RNASeq("CCGU" * repeat("ACGU", 23)), RNASeq("AGGU" * repeat("ACGU", 23))]
  observations = EventObservations{SI}([-Inf, 2.0, 3.0], alignment)
  extents = EventExtents{SI}((0.1, 0.8))
  one_rate = (p, pop, i) -> 1.0
  risk = RiskFunctions{SI}((p, pop, i) -> 0.0, (p, pop, i) -> p[1],
                           (p, pop, i, j) -> 1.0, one_rate)
  priors = RiskPriors{SI}(UnivariateDistribution[], UnivariateDistribution[Uniform(0.2, 0.8)],
                          UnivariateDistribution[], UnivariateDistribution[])
  clock_prior = UnivariateDistribution[Uniform(0.02, 0.25)]
  for split in (false, true), coupled in (false, true)
    rng = StableRNG(273)
    fit = MCMC(observations, extents, pop, initial, risk, priors, JC69abs, clock_prior)
    start!(rng, fit; attempts=12, progress=false)
    mc = first(fit.markov_chains)
    work = LikelihoodWorkspace(SI, 3, PhyloILM)
    for _ in 1:8
      Pathogen.update!(rng, mc, fit, fill(0.002, 1, 1), fill(0.0004, 1, 1), 0.3;
                       event_batches=2, DA_couple=coupled, split_parameters=split,
                       likelihood_workspace=work)
      @test isapprox(mc.current.score.genetic, replay(fit, mc.current).genetic; rtol=1e-13)
      @test work.genetics.proposed === nothing
    end
    @test work.genetics.accepted.model === mc.current.parameters.substitution
    @test any(sm -> sm !== first(mc.substitution_model), mc.substitution_model)
    diagnostics = move_diagnostics(fit)
    @test any(diagnostics.accepted .> 0)
    @test any(diagnostics.accepted .< diagnostics.attempts)
    if split && coupled
      clock = first(propertynames(mc.current.parameters.substitution))
      source = InferenceQuestion(:source, 3, 2)
      @test :coupled in Pathogen._pilot_strategies(fit,(source,),nothing)
      parents = sampling_plan(fit,source,InferenceQuestion(:source,3,1))
      choices = question_draws(fit,parents;burnin=0)
      @test all(isapprox.(choices.value[1:2:end] .+ choices.value[2:2:end],1.0))
      pilot = tune_sampler(rng, fit, InferenceQuestion(:parameter, clock), source;
                           strategies=[:joint, :course, :coupled], event_batches=2,
                           warmup=4, sweeps=8, batches=2)
      @test pilot.timing.strategy == [:joint, :course, :coupled]
      @test length(pilot.plan.moves) == 3
      @test pilot.plan.options.event_batches == 2
      @test pilot.plan.options.split_parameters == (pilot.plan.strategy !== :joint)
      @test pilot.plan.options.DA_couple == (pilot.plan.strategy === :coupled)
      iterate!(rng, fit, 3, pilot.plan; progress=false)
      @test isapprox(first(fit.markov_chains).current.score,
                     replay(fit, first(fit.markov_chains).current); atol=1e-9)
      @test all(isfinite, posterior_estimates(fit, pilot.plan).estimate)
    end
  end
end

@testset "Compare conditional parent estimates with full genetic replay" begin
  model, h, links, samples = genetic_cache_fixture(67)
  p = (rate=.15,)
  m = model()
  probabilities = source_probabilities(m,h,p;sources=links)
  original = copy(links)
  for (k,t) in enumerate(links)
    weights = probabilities[t.child]
    origins = collect(keys(weights))
    # Hold every other parent fixed. The normalized ratio includes
    # assignment, epidemic and genetic contributions on a fresh tree.
    logtarget = map(origins) do src
      z = copy(links)
      z[k] = Transmission(t.child,src)
      sum(replay(m,h,p;sources=z))
    end
    exact = exp.(logtarget .- maximum(logtarget))
    @test [weights[o] for o in origins] ≈ exact ./ sum(exact)
  end
  @test links == original
end
