@testset "Recurrent ancestry, sample ownership and conditional parents" begin
  g = DiseaseGraph([:clear, :latent, :mild, :severe], [
    Transition(:acquire, :clear, :latent; acquisition=true),
    Transition(:onset, :latent, :mild), Transition(:progress, :mild, :severe),
    Transition(:recover, :mild, :clear), Transition(:discharge, :severe, :clear)
  ]; infectious=[:mild, :severe])
  pop = Population(DataFrame(id=1:3))
  initial, window = [:mild, :clear, :clear], (0.0, 7.0)
  rates = (acquire=SourceRates(0.2, ones(3, 3)), onset=1.0, progress=0.1,
           recover=0.5, discharge=0.4)
  # Person 1 infects 2, recovers, then acquires from 2. Person 3
  # is unsampled with no descendants. Person 2 is an unsampled ancestor.
  h = History(g, initial, window, [
    Event(31, 2, :acquire, 1.0), Event(32, 2, :onset, 1.5),
    Event(16, 1, :recover, 2.0), Event(52, 3, :acquire, 2.5),
    Event(19, 1, :acquire, 4.0), Event(74, 1, :onset, 5.0),
    Event(1, 2, :progress, 5.5)])
  a, b, c, second = EpisodeID(1, 0), EpisodeID(2, 31), EpisodeID(3, 52), EpisodeID(1, 19)
  links = [Transmission(second, b), Transmission(b, a), Transmission(c, b)]
  samples = [SequenceSample(81, 1, 6.0, RNASeq("G")), SequenceSample(11, 1, 1.0, RNASeq("A")),
             SequenceSample(80, 1, 4.5, RNASeq("C"))]
  clock(p) = JC69(p.λ)
  function model(root)
    return EpidemicModel(PhyloILM, g, pop, initial, window, rates;
                         genetics=GeneticData(clock, samples; root=root))
  end
  m, p = model(:independent), (λ=0.3,)
  part = first(genealogy(m, h, links))
  tree, leaves = part.tree, part.leaves
  @test part.episodes == Dict(11 => a, 80 => second, 81 => second)
  @test length(tree.nodes) == 8
  @test sort(findleaves(tree)) == sort(collect(values(leaves)))
  @test [Pathogen.distance(tree, leaves[k]) for k in (11, 80, 81)] == [1.0, 4.5, 6.0]
  @test Pathogen.distance(tree, parentnode(tree, leaves[11]), leaves[11]) == 0
  @test Pathogen.distance(tree, parentnode(tree, leaves[80]), leaves[80]) == 0
  @test length(Pathogen.PhyloModels.PhyloTrees._treeplot(tree)[3]) == 3

  # Serial samples A, C, G lie on a single lineage, with no hidden
  # ancestral states at the sampled nodes. JC69 off-diagonal probabilities
  # depend only on the elapsed time between consecutive samples.
  change(t) = (1 - exp(-p.λ * t)) / 4
  expected = log(0.25 * change(3.5) * change(1.5))
  score = replay(m, h, p; sources=links, priors=(λ=Uniform(0.1, 0.5),))
  @test isfinite(sum(score))
  @test score.genetic ≈ expected
  @test score.prior ≈ -log(0.4)

  # Adding a hidden episode before the second sampled one must not
  # shift either of the later samples to that new episode.
  extra = [Event(21, 1, :acquire, 2.125), Event(22, 1, :onset, 2.25),
           Event(23, 1, :recover, 2.75)]
  longer = History(g, initial, window, [h.events; extra])
  augmented = [links; Transmission(EpisodeID(1, 21), b)]
  @test first(genealogy(m, longer, augmented)).episodes == part.episodes
  @test replay(m, longer, p; sources=augmented).genetic ≈ expected
  @test replay(m, h, p; sources=links).genetic ≈ expected
  @test replay(m, retime(h, 19, 4.75), p; sources=links).genetic == -Inf
  @test_throws ArgumentError genealogy(m, h, [links; first(links)])

  # With two independent introductions the first two observations are
  # independent stationary draws. An explicit shared root changes that.
  external = [Transmission(second, nothing); links[2:3]]
  @test [t.root for t in genealogy(m, h, external)] == [0.0, 4.0]
  @test replay(m, h, p; sources=external).genetic ≈ log(0.25^2 * change(1.5))
  shared = model(-1.0)
  @test first(genealogy(shared, h, external)).root == -1.0
  @test replay(shared, h, p; sources=external).genetic ≈ log(0.25 * change(7.5) * change(1.5))
  @test_throws ArgumentError model(0.5)
  # A sample between recovery and the next acquisition belongs to neither
  # episode. The one-pass report convention cannot override this rule.
  gap = [SequenceSample(90, 1, 3.0, RNASeq("A"))]
  for root in (:independent, -1.0)
    data = GeneticData(clock, gap; root=root)
    absent = EpidemicModel(PhyloILM, g, pop, initial, window, rates; genetics=data)
    @test replay(absent, h, p; sources=links).genetic == -Inf
    @test_throws ArgumentError genealogy(h, links, data)
  end
  @test_throws ArgumentError model(:legacy)
  @test_throws ArgumentError genealogy(h, links, GeneticData(clock, gap; root=:legacy))
  preset = DiseaseGraph(SIR)
  extended = DiseaseGraph(preset.states, preset.transitions;
                          infectious=[:I], episode_states=[:I,:R])
  @test !Pathogen._one_pass_preset(extended)

  # Condition on all other links. The external weight is 0.2 times
  # the stationary probability of C, the internal weight is P(A → C).
  terms = source_probabilities(m, h, p; sources=links)[second]
  @test terms[b] ≈ change(3.5) / (change(3.5) + 0.2 * 0.25)
  @test terms[b] + terms[nothing] ≈ 1.0
  @test_throws ArgumentError source_probabilities(m, h, p)
  @test_throws ArgumentError sample_sources(m, h, p)
  # A fixed recurrent path still admits moves on the sequence clock
  # and on the parent of every acquisition, including initial sources.
  rng = MersenneTwister(361)
  fit = MCMC(m; hidden=Int[], parameters=p, priors=(λ=Uniform(0.1, 0.5),))
  start!(rng, fit; history=h)
  iterate!(rng, fit, 12; moves=(ResampleSources(), UpdateParameters()))
  draws = first(fit.markov_chains).draws
  @test all(d -> isfinite(sum(d.score)) && sum(d.score) ≈ sum(replay(fit, d)), draws)
  @test length(unique(history_draws(fit, 1).λ)) > 1
  @test first(genealogy(m, last(draws))).episodes[11] == a
  @test sample_sources(fit, last(draws)) == last(draws).sources
  # If B acquired externally, the first sample is independent of both
  # later samples under either possible parent of A's second episode.
  function conditional(d)
    Transmission(b, a) in d.sources || return 1 / 1.2
    w = (1 - exp(-3.5 * d.parameters.λ)) / 4
    return w / (w + 0.2 * 0.25)
  end
  attribution = source_probabilities(fit, 1; episode=1)
  @test attribution.occurrence == 1.0
  @test attribution.probabilities[(2, 1)] ≈ mean(conditional(d) for d in draws[2:end])
end

@testset "Sequence simulation and observation support" begin
  g, pop = DiseaseGraph(:SIS), Population(DataFrame(id=[1]))
  spec(data) = EpidemicModel(PhyloILM, g, pop, [:I], (0, 1000),
    (acquire=SourceRates(0.0, zeros(1, 1)), recover=0.0); genetics=data)
  # At this length all rows of the transition matrix are the stationary
  # frequencies. Using columns instead would produce uniform frequencies.
  model = F81(1.0, 0.625, 0.125, 0.125, 0.125)
  rng = MersenneTwister(34)
  sim = simulate!(rng, Simulation(spec(GeneticData(model))))
  schedule = [SequenceSample(71, 1, 1000), SequenceSample(43, 1, 1000)]
  data = observe(rng, sim, schedule; seq_len=512, sequence_type=DNASeq)
  @test first(genealogy(sim.history, sim.sources, data)).episodes[43] == EpisodeID(1, 0)
  seq = data.sequences[43]
  @test seq isa DNASeq
  @test seq == data.sequences[71]
  n = count(seq.data[1, :])
  @test n > 256
  score = replay(spec(data), sim.history; sources=sim.sources)
  @test score.genetic ≈ n * log(0.625) + (512 - n) * log(0.125)

  s = SequenceSample(3, 1, 1, DNASeq("A"))
  impossible = GeneticData(JC69(0.1), [s, SequenceSample(4, 1, 1, DNASeq("C"))])
  @test replay(spec(impossible), sim.history; sources=sim.sources).genetic == -Inf
  for hky in (HKY85abs(1.0, 1.0, 1/32, 1/32, 11/32, 19/32),
              HKY85abs(1.0, 1.0, 3/32, 1/32, 10/32, 18/32))
    for (base, expected) in (("G", -Inf), ("A", log(hky.πA)))
      same_time = GeneticData(hky, [s, SequenceSample(4, 1, 1, DNASeq(base))])
      @test replay(spec(same_time), sim.history; sources=sim.sources).genetic ≈ expected
    end
  end
  short = GeneticData(JC69(0.1), [SequenceSample(2, 1, 0, DNASeq("A")),
                                   SequenceSample(3, 1, 1e-18, DNASeq("C"))])
  @test replay(spec(short), sim.history; sources=sim.sources).genetic ≈
        log(0.25) + log(-0.25 * expm1(-0.1 * 1e-18))
  @test_throws ArgumentError GeneticData(model, [s, s])
  @test_throws ArgumentError GeneticData(model, [s, SequenceSample(5, 1, 2, RNASeq("U"))])
  @test_throws DimensionMismatch GeneticData(model, [s, SequenceSample(5, 1, 2, DNASeq("AA"))])
  @test_throws ArgumentError observe(rng, sim, [SequenceSample(5, 1, 1001)]; seq_len=1)
end

@testset "Small positive site probabilities survive pruning" begin
  # Each base occurs at 40 leaves. The product is the same for all
  # root bases but is smaller than the least positive Float64.
  tree = Tree()
  addnode!(tree)
  leaves = NodeRNA()
  for i in 1:160
    Pathogen._append_tree_branch!(tree, 1, 0.01)
    leaves[i+1] = RNASeq(("AA", "CC", "GG", "UU")[mod1(i, 4)])
  end
  decay = exp(-0.001)
  expected = 80 * (log(0.25 + 0.75 * decay) + 3 * log(0.25 - 0.25 * decay))
  @test Pathogen._sequence_loglikelihood(tree, JC69(0.1), leaves) ≈ expected
end

@testset "Sample support under one-pass date proposals" begin
  # The specified observation bounds allow infection after the sample.
  # Such a proposal must lose its sequence support without aborting the chain.
  rng = StableRNG(213)
  pop = Population(DataFrame(x=[1.0]))
  obs = EventObservations{SI}([1.0], Union{Nothing,RNASeq}[RNASeq("AC")])
  extents = EventExtents{SI}((-1.0, 1.0))
  rf = RiskFunctions{SI}((p, pop, i) -> p[1], (p, pop, i) -> 1.0,
                         (p, pop, i, j) -> 0.0, (p, pop, i) -> 1.0)
  priors = RiskPriors{SI}(UnivariateDistribution[Uniform(1.0, 2.0)],
                          (UnivariateDistribution[] for _ in 1:3)...)
  fit = MCMC(obs, extents, pop, rf, priors, JC69abs, UnivariateDistribution[Uniform(0.01, 0.1)])
  network = TransmissionNetwork(1)
  network.external[1] = true
  bad = Events{SI}([1.25])
  @test_throws ArgumentError generate(Tree, bad, obs, network)
  for (events, expected) in ((bad, -Inf), (Events{SI}([0.75]), 2log(0.25)))
    tree, data = Pathogen._sequence_data(events, obs, network)
    @test Pathogen._sequence_loglikelihood(tree, JC69(0.05), data) ≈ expected
  end
  start!(rng, fit; attempts=24, progress=false)
  iterate!(rng, fit, 24, 1.0; progress=false)
  mc = first(fit.markov_chains)
  @test all(d -> d.infection[1] <= 1, mc.events)
  @test mc.current.score.genetic ≈ replay(fit, mc.current).genetic
end

@testset "An initial combined score recovers its sequence and prior terms" begin
  # A bystander's large integrated risk selects the high precision ratio.
  # An unused parameter with uniform prior must still be free to move.
  pop = Population(DataFrame(i=1:2))
  one_rate = (p, pop, i) -> 1.0
  rf = RiskFunctions{SIR}((p, pop, i) -> i == 1 ? 1.0 : 1e13, one_rate,
                           (p, pop, i, j) -> 0.0, one_rate, one_rate)
  rp = RiskParameters{SIR}([1.5], (Float64[] for _ in 1:4)...)
  priors = RiskPriors{SIR}(UnivariateDistribution[Uniform(0.0, 3.0)],
                            (UnivariateDistribution[] for _ in 1:4)...)
  obs = EventObservations{SIR}([1.0, NaN], [2.0, NaN],
    Union{Nothing,RNASeq}[RNASeq(repeat("A", 100)), nothing])
  fit = MCMC(obs, EventExtents{SIR}(1.0, 1.0), pop, rf, priors, JC69abs,
             UnivariateDistribution[Uniform(0.01, 0.1)])
  events = Events{SIR}([0.5, NaN], [1.5, NaN])
  net = TransmissionNetwork(2)
  net.external[1] = true
  sm = JC69(0.05)
  prior = -log(3) - log(0.09)
  sequence = 100log(0.25)
  base = Pathogen.loglikelihood(rp, rf, events, pop, fit.starting_states)[1] + prior + sequence
  mc = MarkovChain(StableRNG(330), fit, EpidemicState(events,net,(risk=rp,substitution=sm)))
  @test mc.log_base_posterior ≈ base
  Pathogen.update!(StableRNG(331), mc, fit, fill(1e-6, 1, 1), zeros(0, 0), 0.0;
                   event_batches=0, DA_couple=true)
  @test Pathogen._changed_risks(mc.current.parameters.risk, rp)
  @test mc.draws[1].score.genetic ≈ sequence
  @test mc.draws[1].score.prior ≈ prior
  @test mc.current.score.genetic ≈ replay(fit, mc.current).genetic
  @test mc.log_posterior[end] ≈ sum(replay(fit, mc.current))
end
