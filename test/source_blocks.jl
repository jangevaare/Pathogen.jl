# C and D have identical samples at eight independent sites. If they
# share a parent, the total branch length between samples is 3.5 days.
function source_block_fixture(; outside=true, sites=8)
  both = (1+3exp(-3.5 * 0.02))^sites
  ratio = sqrt(both)
  pair = zeros(4,4)
  pair[1,3:4] .= 1.
  outside || (pair[2,3:4] .= 1.)
  samples = [SequenceSample(11,3,3.,DNASeq(repeat("A",sites))),
             SequenceSample(12,4,3.5,DNASeq(repeat("A",sites)))]
  rates = (infection=SourceRates(outside ? ratio : 0.,pair),)
  model = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:4)),[:I,:I,:S,:S],(0,4),
                        rates; genetics=GeneticData(JC69(0.02),samples))
  h = History(model.graph,model.initial,model.window,[Event(72,3,:infection,1.5),
                                                       Event(63,4,:infection,2.5)])
  fit = MCMC(model;fixed_paths=h)
  origin = outside ? nothing : EpisodeID(2,0)
  links = [Transmission(EpisodeID(4,63),origin),Transmission(EpisodeID(3,72),origin)]
  return fit, operator_draw(fit,h,links), both
end

@testset "Exact sums retain fixed parents and their evidence" begin
  fit, d, factor = source_block_fixture()
  a, b = EpisodeID(3,72), EpisodeID(4,63)
  all_unknown = EpidemicState(d.history)
  fixed_b = EpidemicState(d.history; transmissions=[Transmission(b,nothing)])
  r = sqrt(factor)
  for power in (0.,0.3,1.)
    target = GeneticTarget(power)
    base = d.score.epidemic - 8 * power * log(16)
    full = base + log((factor + 2r + factor^power)/(1+r)^2)
    @test logtarget(fit, all_unknown; integrate_sources=:all, target=target) ≈ full
    @test logtarget(fit, d; integrate_sources=(b,a), target=target) ≈ full
    # The remaining external introduction means the two observations
    # are independent under both choices for the integrated parent.
    @test logtarget(fit, fixed_b; integrate_sources=(a,), target=target) ≈ base + log(r/(1+r))
    @test logtarget(fit, all_unknown; integrate_sources=(a,), target=target) == -Inf
  end
  for children in ((), (a,a), (EpisodeID(1,0),), :none)
    @test_throws ArgumentError logtarget(fit, d; integrate_sources=children)
  end
  @test_throws ArgumentError logtarget(fit, d; integrate_sources=:all, max_assignments=3)
end

@testset "Draw competing sources together at any sequence power" begin
  for outside in (false,true)
    fit, d, factor = source_block_fixture(; outside=outside)
    m = fit.problem.model
    move = ResampleSources((4,3); max_assignments=4)
    # Reverse the order of children in storage. Row indices follow
    # acquisitions, never storage positions or person numbers.
    table = Pathogen._source_table(move,m,d)
    @test table.positions == [2,1]
    @test table.genetic ≈ [s.genetic for s in
      [replay(fit,Pathogen._assignment(table,i,d,m)) for i in 1:4]]
    @test Pathogen._source_table(ResampleSources(:all),m,d).genetic ≈ table.genetic
    for beta in (0.,0.3,1.)
      problem = Pathogen._with_target(fit.problem,GeneticTarget(beta))
      expected = outside ? [factor,sqrt(factor),sqrt(factor),factor^beta] :
                           [factor^beta,1.,1.,factor^beta]
      expected ./= sum(expected)
      norm = Pathogen._source_logmass(table,beta)
      @test [exp(Pathogen._row_logweight(table,beta,i)-norm) for i in 1:4] ≈ expected
      work = LikelihoodWorkspace(m)
      edges = cumsum(expected)
      for row in (1,4,2,2,3,1)
        rng = ParticleTape([edges[row]-expected[row]/2])
        d = apply_move(rng,move,problem,d,work)
        @test work.outcome === :accepted && work.genetics.proposed === nothing
        # decode parents in the original storage order
        a = EpisodeID(1,0)
        b = outside ? nothing : EpisodeID(2,0)
        first_source, second_source = outside ? (b,a) : (a,b)
        @test d.sources[1].source == (row <= 2 ? first_source : second_source)
        @test d.sources[2].source == (isodd(row) ? first_source : second_source)
        @test d.score ≈ replay(fit,d)
      end
      frame = work.genetics.accepted
      limited = ResampleSources(:all;max_assignments=3)
      @test apply_move(ParticleTape(Float64[]),limited,problem,d,work) === d
      @test work.outcome === :infeasible && work.genetics.accepted === frame
    end
  end
end

@testset "Repeated children and the rest of the network" begin
  fit, d, (a,b,c,renewed,entry) = introduction_recurrence()
  work = LikelihoodWorkspace(fit.problem.model)
  move = ResampleSources((5,5);episodes=(1,2))
  next = apply_move(ParticleTape([0.]),move,fit.problem,d,work)
  @test next.sources == [t.child in (a,b) ? Transmission(t.child,nothing) : t for t in d.sources]
  @test next.score ≈ replay(fit,next)
  @test all(t -> t.child == renewed || t.source == entry,d.sources)
  missing_child = ResampleSources((5,6);episodes=(3,1))
  @test apply_move(ParticleTape(Float64[]),missing_child,fit.problem,d,work) === d
  @test work.outcome === :infeasible
  @test_throws ArgumentError ResampleSources((2,2))
  @test_throws ArgumentError ResampleSources((1,0))
  @test_throws ArgumentError ResampleSources((1,2);episodes=(1,))
  @test_throws ArgumentError ResampleSources((2,3);max_assignments=0)
  @test_throws ArgumentError ResampleSources(:unknown)
  @test_throws ArgumentError apply_move(StableRNG(31),ResampleSources((1,8)),fit.problem,d,work)
end

@testset "Sum over rare parents even when the initial network misses them" begin
  fit,d,factor = source_block_fixture()
  block = ResampleSources((3,4))
  both(t) = all(link -> link.source == EpisodeID(1,0),t.sources)
  function if_local(t)
    links = Dict(e.child.individual => e.source for e in t.sources)
    return links[3] === nothing ? missing : links[4] !== nothing
  end
  r = sqrt(factor)
  reference = factor/(2factor+2r)
  evidence = d.score.epidemic - 8log(16) + log((2factor+2r)/(1+r)^2)
  for mix in (0.,0.4,1.), powers in (nothing,(0.,0.2,0.9,1.))
    run = annealed_smc(ParticleTape(fill(0.,8)),fit;history=d.history,particles=1,sweeps=0,
                       source_mix=mix,powers=powers,source_block=block)
    @test !both(first(run.draws))
    @test first(run.draws).score ≈ replay(fit,first(run.draws))
    @test all(==(1),run.stages.summed)
    @test first(run.stages.log_increment) ≈ d.score.epidemic
    @test run.log_normalizer ≈ evidence
    @test particle_estimate(both,run).estimate == 0
    ans = particle_estimate(both,run;source_block=block)
    @test ans.estimate ≈ reference
    @test ans.occurrence ≈ 1 && ans.effective_particles ≈ 1
    when = particle_estimate(if_local,run;source_block=block)
    @test when.occurrence ≈ 0.5
    @test when.estimate ≈ factor/(factor+r)
  end
  # Restore opposite assignments in two copies after a failed proposal.
  function half(rng,problem,p,h)
    rand(rng) < 0.5 ? (history=h,logdensity=-log(2)) : nothing
  end
  tape = ParticleTape([0.7,0.2,0.,0.,0.,0.4,0.2,0.8])
  run = annealed_smc(tape,fit;history=d.history,particles=2,sweeps=0,proposal=half,
                     source_block=block,resample_threshold=0.8)
  @test run.stages.summed == [1,2]
  @test run.ancestors == [2,2] && run.stages.resampled == [true,false]
  @test both.(run.draws) == [false,true]
  @test run.log_normalizer ≈ evidence
  # Only sum the first acquisition. The unselected parent's proposal
  # still contributes the ratio of its hazard probability to one half.
  partial = annealed_smc(ParticleTape(fill(0.,4)),fit;history=d.history,particles=1,sweeps=0,
                         source_mix=1.,source_block=ResampleSources(3))
  @test partial.log_normalizer ≈ d.score.epidemic - 8log(16) + log(2r/(1+r))
  @test_throws ArgumentError annealed_smc(fit;history=d.history,source_block=ResampleSources())
  @test_throws ArgumentError particle_estimate(both,partial;source_block=(3,4))
  @test_throws ArgumentError particle_estimate(both,partial;source_block=ResampleSources(3;proposals=1))
end

@testset "Assignment support at power zero" begin
  seq = [SequenceSample(1,1,1.,DNASeq("A")), SequenceSample(2,3,1.,DNASeq("C"))]
  m = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:3)),[:I,:I,:S],(0,2),
                    (infection=SourceRates(0.,ones(3,3)),); genetics=GeneticData(JC69(0.2),seq))
  h = History(m.graph,m.initial,m.window,[Event(6,3,:infection,1.)])
  fit = MCMC(m; fixed_paths=h)
  for u in (0.,0.9)
    run = annealed_smc(ParticleTape([u,0.,0.]),fit; history=h,source_block=ResampleSources(:all),
                       particles=1,sweeps=0)
    @test run.draws[1].sources[1].source == EpisodeID(2,0)
    @test run.stages.log_increment ≈ [-2.,-log(16)]
    @test run.log_normalizer ≈ -2-log(16)
    @test run.draws[1].score ≈ replay(fit,run.draws[1])
  end

  # Only person 2 is compatible. Its rate times its prior weight is
  # too small for a Float64, but the log probability is finite.
  rates = ones(3,3)
  rates[2,3] = 1.e-200
  model = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:3)),[:I,:I,:S],(0,2),
                        (infection=SourceRates(0.,rates),); genetics=GeneticData(JC69(0.2),seq),
                        tnprior=TransmissionNetworkPrior(zeros(3),rates))
  rare = MCMC(model; fixed_paths=h)
  grouped = annealed_smc(ParticleTape([0.5,0.5,0.5]),rare;history=h,particles=1,
                         sweeps=0,source_block=ResampleSources(3))
  mixed = annealed_smc(ParticleTape([0.25,0.75]),rare;history=h,particles=2,
                       sweeps=0,source_mix=1.,resample_threshold=0.)
  for run in (grouped,mixed)
    @test length(run.draws) == 1
    @test run.draws[1].sources[1].source == EpisodeID(2,0)
    @test run.log_normalizer ≈ -1 + 2log(1.e-200) - log(16)
  end
end

@testset "Conditional weights vary by clock, with bounded work" begin
  fit,h,_,_ = powered_fixture(estimate=true)
  group = ResampleSources(:all)
  run = annealed_smc(StableRNG(4325),fit;history=h,source_block=group,particles=16,
                     source_mix=0.83,resample_threshold=0.,conditional_ess=0.997,sweeps=0)
  # The mismatch probability changes with each proposed clock.
  ll = [-expm1(-2*d.parameters.clock) for d in run.draws]
  @test size(run.stages,1) > 2
  @test all(x -> x ≈ 0.997,run.stages.conditional_ess[2:end-1])
  expected = (1 .+ 2 .* ll) ./ 48
  @test run.weights ≈ expected ./ sum(expected)
  @test run.log_normalizer ≈ log(sum(expected)/16) + log(1.5) - 2.25
  @test all(d -> d.score ≈ replay(fit,d),run.draws)
  # When a table would exceed the cap, no candidate is pruned.
  limited = ResampleSources(:all;max_assignments=1)
  runs = [annealed_smc(StableRNG(652),fit;history=h,source_block=b,particles=12,
                        powers=(0.,0.4,1.),sweeps=0) for b in (limited,nothing)]
  @test all(iszero,runs[1].stages.summed)
  @test runs[1].weights ≈ runs[2].weights
  @test runs[1].log_normalizer ≈ runs[2].log_normalizer

  prior = TransmissionNetworkPrior([1., 0., 0.], ones(3, 3))
  study = three_person_clock_study(; network_prior=prior)
  result = annealed_smc(StableRNG(354), study; particles=4, source_block=group, sweeps=1)
  @test all(==(4), result.stages.summed)
  for draw in result.draws
    @test draw.components ≈ logtarget(study, draw.state; components=true).components
  end
end

@testset "Retain small conditional masses and check the whole roster" begin
  fit,d,_ = source_block_fixture(;outside=false,sites=600)
  group = ResampleSources(:all)
  run = annealed_smc(StableRNG(113),fit;history=d.history,particles=1,sweeps=0,source_block=group)
  split(t) = t.sources[1].source == t.sources[2].source ? missing : 1.
  p = particle_estimate(split,run;source_block=group)
  @test p.occurrence == 0.
  @test p.log_occurrence ≈ -600log1p(3exp(-3.5 * 0.02))
  @test p.used == 1 && p.estimate == 1 && p.effective_particles == 1
  for bad in (ResampleSources((1,5)),ResampleSources((5,1)))
    @test_throws ArgumentError apply_move(StableRNG(13),bad,fit.problem,d,LikelihoodWorkspace(fit.problem.model))
    @test_throws ArgumentError annealed_smc(fit;history=d.history,source_block=bad)
    @test_throws ArgumentError particle_estimate(split,run;source_block=bad)
  end
end

@testset "Resampling copies a mixture of eligible and oversized tables" begin
  samples = [SequenceSample(1,3,3.,DNASeq("A")),SequenceSample(2,2,3.,DNASeq("A"))]
  rates = (infection=SourceRates([0.,1.,0.],[0. 1. 0.; 0. 0. 0.; 1. 1. 0.]),)
  m = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:3)),[:S,:S,:I],(0,4),
                    rates;genetics=GeneticData(JC69(0.2),samples))
  b = Event(21,2,:infection,2.)
  fit = MCMC(m;fixed_paths=Dict(2=>[b],3=>Event[]))
  child = Transmission(EpisodeID(2,21),nothing)
  small = operator_draw(fit,History(m.graph,m.initial,m.window,[b]),[child])
  large = operator_draw(fit,History(m.graph,m.initial,m.window,[Event(42,1,:infection,1.),b]),
                        [Transmission(EpisodeID(1,42),EpisodeID(3,0)),child])
  # If A acquires before B, B has a third possible source.
  group = ResampleSources(:all;max_assignments=2)
  particles = [small,large,small,large]
  tables = Pathogen._particle_tables(group,fit,particles)
  @test (tables .=== nothing) == [false,true,false,true]
  lw = log.([0.44,0.54,0.01,0.01])
  setting = (powers=[0.,0.5,1.],)
  next,_,increment = Pathogen._integrated_step!(lw,particles,tables,setting,1,0.)
  r = (1 + sqrt(1+3exp(-0.4)))/2
  expected = [0.44r,0.54,0.01r,0.01] ./ 4
  @test exp(increment) ≈ sum(expected)
  @test exp.(lw) ≈ expected ./ sum(expected)
  ids = Pathogen._systematic_indices(ParticleTape([0.6]),exp.(lw),4)
  @test ids == [1,1,2,2]
  copies = deepcopy.(particles[ids])
  Pathogen._restore_blocks!(ParticleTape([0.,0.99]),fit,copies,tables,ids,next)
  @test copies[1].sources[1].source === nothing
  @test copies[2].sources[1].source == EpisodeID(3,0)
  @test all(d -> d.sources == large.sources,copies[3:4])
  @test all(d -> d.score ≈ replay(fit,d),copies)
  # A change of A's path in one copy must affect the next projection.
  copies[1] = large
  copies[4] = small
  updated = Pathogen._particle_tables(group,fit,copies)
  @test (updated .=== nothing) == [true,false,true,false]
end

@testset "Two chains agree on a cluster and disagree on its common parent" begin
  fit, d, _ = source_block_fixture(outside=false,sites=64)
  rng = StableRNG(6138)
  for i in 1:2
    links = [Transmission(t.child,EpisodeID(i,0)) for t in d.sources]
    start!(rng,fit; history=d.history,sources=links)
  end
  report = transmission_diagnostics(fit;burnin=0)
  @test isempty(report.pairs) && isempty(report.directions)
  @test report.overlap.shared_mass == [1.]
  shared = report.shared_parents
  @test shared.person1 == [3] && shared.person2 == [4]
  @test shared.chain1 == [1] && shared.chain2 == [2]
  @test shared.source1 == [1] && shared.source2 == [2]
  @test shared.source_episode1 == [0] && shared.source_episode2 == [0]
  @test shared.n1 == [1] && shared.n2 == [1]
  @test shared.contrast == [1.]
  @test isempty(transmission_diagnostics(fit;burnin=0,max_cases=1).shared_parents)
  @test isempty(transmission_diagnostics(fit;burnin=0,min_present=2).shared_parents)
  # Fix the pilot schedule at each starting explanation while it records
  # the discrepancy. Only a subsequent joint step can change both links.
  base = sampling_plan(fit,(ResampleSources(3;episode=2),))
  trial(n) = tune_transmission(rng,fit,base; warmup=0,sweeps=3,max_sources=0,max_assignments=n)
  pilot = trial(4)
  @test pilot.diagnostics.shared_parents.contrast == [1.]
  @test pilot.plan.moves == (base.moves...,ResampleSources((3,4);max_assignments=4))
  @test trial(0).plan.moves == base.moves
  cheap = trial(3)
  @test cheap.plan.moves == (base.moves...,ChangeSharedSource((3,4)))
  @test any(note -> occursin("exceeded the limit",note),cheap.plan.notes)
  # A move between two common parents cannot split the pair. Keep
  # single-parent draws unless a broad one is already scheduled.
  small = tune_transmission(rng,fit,base;warmup=0,sweeps=3,max_assignments=3)
  @test small.plan.moves == (base.moves...,ResampleSources(3; proposals=4),
                             ResampleSources(4; proposals=4),ChangeSharedSource((3,4)))
  full = tune_transmission(rng,fit,base;warmup=0,sweeps=3,max_assignments=0,
                           source_proposals=0)
  @test full.plan.moves == (base.moves...,ResampleSources(3),ResampleSources(4))
  @test_throws ArgumentError tune_transmission(rng,fit,base;source_proposals=-1)
  @test isempty(Pathogen._targeted_links(report,0.2,1,2,(ChangeSharedSource((3,4)),),
                                        (ResampleSources(),)))
  tempered = TemperedMCMC(rng,fit,small.plan;powers=(1.,0.),swap_every=1)
  iterate!(tempered,2)
  @test all(mc -> all(x -> x.score ≈ replay(fit,x), mc.draws), tempered.cold.markov_chains)
  @test_throws ArgumentError trial(-1)
  @test all(mc -> length(mc.draws) == 1, fit.markov_chains)
  iterate!(rng,fit,5,pilot.plan)
  stats = move_diagnostics(fit)
  name = Pathogen._move_name(last(pilot.plan.moves))
  grouped = [endswith(label,name) for label in stats.move]
  @test stats.attempts[grouped] == [5,5] && all(iszero,stats.infeasible[grouped])
  @test all(mc -> all(x -> x.score ≈ replay(fit,x), mc.draws),fit.markov_chains)
end

@testset "Compare individual shared parents conditional on both episodes" begin
  # Three of five histories in the first chain contain both episodes.
  # The third such history is split across the two parents. In the
  # second chain one history has two outside sources.
  fit,d,_ = source_block_fixture(outside=true)
  starts = [Pathogen._TransmissionTrace() for i in 1:2]
  for (c, assignments) in enumerate((((1,1),(1,1),(2,1),(1,-1),(-1,1)),
                                     ((2,2),(2,2),(2,2),(0,0))))
    for (j,s) in enumerate(assignments)
      links = [Transmission(EpisodeID(i,i+10j),r==0 ? nothing : EpisodeID(r,0))
               for (i,r) in zip((3,4),s) if r>=0]
      h = d.history
      events = [Event(i+10j,i,:infection,t) for (i,r,t) in zip((3,4),s,(1.5,2.5)) if r>=0]
      path = History(h.graph,h.initial,h.window,events)
      Pathogen._record_links!(starts[c],j,EpidemicState(path;transmissions=links))
    end
  end
  shared = Pathogen._link_tables(starts,2,3).shared_parents
  @test shared.n1 == [3] && shared.n2 == [4]
  @test shared.gap1 ≈ [2/3] && shared.gap2 ≈ [3/4]
  @test shared.contrast ≈ [2/3]
  @test isempty(Pathogen._link_tables(starts,2,4).shared_parents)
  # These illustrative runs include a second common source that has
  # zero risk in this model. The pilot must decline the joint move.
  row = shared[1,:]
  @test Pathogen._shared_assignment_count(fit,d,ResampleSources((3,4)),row) == 0
end

@testset "Match proposed common parents by acquisition number across histories" begin
  fit,d,(a,b,c,parent,entry) = introduction_recurrence()
  h = d.history
  shifted = History(h.graph,h.initial,h.window,[Event(800-e.id,e.individual,e.transition,e.time) for e in h])
  replace_id(k) = k === nothing || k.id == 0 ? k : EpisodeID(k.individual,800-k.id)
  links = [Transmission(replace_id(t.child),replace_id(t.child in (b,c) ? parent : t.source))
           for t in d.sources]
  other = operator_draw(fit,shifted,links)
  traces = [Pathogen._TransmissionTrace() for i in 1:2]
  Pathogen._record_links!(traces[1],1,d)
  Pathogen._record_links!(traces[2],1,other)
  row = Pathogen._link_tables(traces,4,1).shared_parents[1,:]
  @test (row.source1,row.source_episode1) == (2,0)
  @test (row.source2,row.source_episode2) == (1,1)
  @test (row.person1,row.episode1,row.person2,row.episode2) == (5,2,6,1)
  for draw in (d,other)
    @test Pathogen._shared_assignment_count(fit,draw,ResampleSources((5,6);episodes=(2,1)),row) > 0
    # At the first acquisition of 5, person 1 was infectious in the entry
    # episode. The later episode of person 1 cannot explain that event.
    @test Pathogen._shared_assignment_count(fit,draw,ResampleSources((5,6)),row) == 0
  end
end

@testset "Check other disputed parents if the strongest pair is no longer eligible" begin
  pop = Population(DataFrame(id=1:5))
  g = DiseaseGraph(:SIS)
  pair = zeros(5,5)
  pair[1:3,4:5] .= 1.
  m = EpidemicModel(PhyloILM,g,pop,[:I,:I,:I,:S,:S],(0.,4.),
                    (acquire=SourceRates(0.,pair),recover=1.);
                    genetics=GeneticData(JC69(0.2),[SequenceSample(55,5,3.5,DNASeq("A"))]))
  fit = MCMC(m;fixed_paths=Dict(1=>Event[],2=>Event[],
                             4=>[Event(42,4,:acquire,1.5)],5=>[Event(62,5,:acquire,2.5)]))
  function from(parent)
    endtime = parent == 3 ? 3.0 : 1.0
    h = History(g,m.initial,m.window,[Event(31,3,:recover,endtime),
                Event(42,4,:acquire,1.5),Event(62,5,:acquire,2.5)])
    return operator_draw(fit,h,[Transmission(EpisodeID(i,k),EpisodeID(parent,0))
                                for (i,k) in ((4,42),(5,62))])
  end
  candidates = from.(1:3)
  traces = [Pathogen._TransmissionTrace() for i in 1:3]
  for (i,origins) in enumerate(((1,1,1,1),(3,3,3,1),(2,2,1,1))), (j,origin) in enumerate(origins)
    Pathogen._record_links!(traces[i],j,candidates[origin])
  end
  shared = Pathogen._link_tables(traces,2,2).shared_parents
  @test shared.contrast == [0.75] && shared.source2 == [3]
  # Only 1 and 2 could infect both recipients at the final pilot dates.
  pilots = [(current=candidates[1],) for _ in 1:3]
  selection(cutoff) = Pathogen._shared_moves(fit,pilots,shared,cutoff,1,4,String[],traces,2)
  @test selection(0.5) == (ResampleSources((4,5);max_assignments=4),)
  @test isempty(selection(0.6))
end

@testset "A limited comparison retains the full conditional distribution" begin
  # Four possible origins including outside. Source 1 and the recipient
  # have identical sequences. The network prior changes their odds.
  samples = [SequenceSample(12,1,3.,DNASeq("AA")),SequenceSample(13,4,3.5,DNASeq("AA"))]
  prior = TransmissionNetworkPrior(ones(4),[0. 0. 0. 0.5; 0. 0. 0. 1.; 0. 0. 0. 1.5; 0. 0. 0. 0.])
  m = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:4)),[:I,:I,:I,:S],(0.,4.),
                    (infection=SourceRates(2.,ones(4,4)),);
                    tnprior=prior,genetics=GeneticData(JC69(0.02),samples))
  h = History(m.graph,m.initial,m.window,[Event(18,4,:infection,1.5)])
  fit = MCMC(m;fixed_paths=h)
  child = EpisodeID(4,18)
  sources = [nothing,EpisodeID(1,0),EpisodeID(2,0),EpisodeID(3,0)]
  draw = operator_draw(fit,h,[Transmission(child,nothing)])
  logs = Pathogen._source_logs(m,m.rates.infection,NamedTuple(),h.initial,zeros(Int,4),4,1)
  p = [0.4,0.1,0.2,0.3]
  q = p ./ 2 .+ 1/8
  u = cumsum(q) .- q ./ 2
  @test first.(logs) == sources && exp.(last.(logs)) ≈ p
  @test Pathogen._parent_pool(ParticleTape(Float64[]),logs,nothing,3) === logs
  move = ResampleSources(4; proposals=2)
  @test_throws ArgumentError ResampleSources(4; proposals=-1)
  @test_throws ArgumentError ResampleSources(proposals=-1)
  @test_throws ArgumentError annealed_smc(fit;history=h,source_block=move)
  @test occursin("proposals=2",Pathogen._move_name(move))
  @test occursin("proposals=2",Pathogen._move_name(ResampleSources(proposals=2)))
  @test Pathogen._move_kind(move,fit.problem) == :gibbs
  # Enumerate both proposal slots, including duplicates and the current
  # parent. Independently compute the score of each JC69 alternative.
  ratio = (1 + 3exp(-3.5 * 0.02))^2
  for beta in (0.,0.3,1.)
    evidence = [1.,ratio^beta,1.,1.]
    truth = p .* evidence
    transition = zeros(4,4)
    for i in 1:4, a in 1:4, b in 1:4
      pool = Pathogen._parent_pool(ParticleTape([u[a],u[b]]),logs,sources[i],2)
      links = [Transmission(child,sources[i])]
      terms = Pathogen._genetic_source_logs(m,h,draw.parameters,links,child,pool,
                                           nothing,GeneticTarget(beta))
      for (parent,logw) in terms
        j = findfirst(x -> x == parent,sources)
        transition[i,j] += q[a]*q[b]*exp(logw)
      end
    end
    @test vec(sum(transition,dims=2)) ≈ ones(4)
    flow = Diagonal(truth) * transition
    @test all(flow .> 0) && flow ≈ transpose(flow)
    work = LikelihoodWorkspace(m)
    problem = Pathogen._with_target(fit.problem,GeneticTarget(beta))
    # Compare the current outside source with two copies of parent 1.
    cut = (p[1]/q[1])/(p[1]/q[1]+2truth[2]/q[2])
    for (x,parent) in ((cut-1.e-7,nothing),(cut+1.e-7,sources[2]))
      result = apply_move(ParticleTape([u[2],u[2],x]),move,problem,draw,work)
      @test first(result.sources).source == parent
      @test result.score ≈ replay(fit,result)
      @test work.outcome === :accepted && work.genetics.proposed === nothing
      @test apply_move(ParticleTape(fill(u[parent === nothing ? 1 : 2],2)),
                       move,problem,result,work) === result
    end
    @test first(draw.sources).source === nothing
  end
  rng = StableRNG(829)
  plan = sampling_plan(fit,(ResampleSources(; proposals=1),))
  run = annealed_smc(rng,fit,plan;history=h,particles=8,sweeps=2)
  @test all(d -> d.score ≈ replay(fit,d),run.draws)

  # Start the pilot at opposite explanations. One acquisition has
  # four eligible origins, so two proposals invoke the limited update.
  for parent in (nothing,sources[2])
    start!(rng,fit;history=h,sources=[Transmission(child,parent)])
  end
  base = sampling_plan(fit,(ResampleSources(4; episode=2),))
  pilot = tune_transmission(rng,fit,base;warmup=0,sweeps=3,source_proposals=2)
  @test last(pilot.plan.moves) === move
  run2 = TemperedMCMC(rng,fit,pilot.plan;powers=(1.,0.),swap_every=1)
  iterate!(run2,4)
  @test all(d.score ≈ replay(fit,d) for mc in run2.cold.markov_chains for d in mc.draws)

  # An impossible candidate has zero weight even at sequence power zero.
  seq = [SequenceSample(1,1,1.5,DNASeq("A")),SequenceSample(2,4,1.5,DNASeq("C"))]
  tied = EpidemicModel(PhyloILM,SI,m.population,h.initial,h.window,m.rates;
                       tnprior=prior,genetics=GeneticData(JC69(0.02),seq))
  fit0 = MCMC(tied;fixed_paths=h)
  d = operator_draw(fit0,h,[Transmission(child,sources[4])])
  problem = Pathogen._with_target(fit0.problem,GeneticTarget(0.))
  tape = ParticleTape([u[2],u[2],0.])
  @test apply_move(tape,move,problem,d,LikelihoodWorkspace(tied)) === d
end

@testset "Integrate parents through an insertion and a deletion" begin
  # A and C have different bases at the moment C acquires. A direct
  # transmission has zero genetic likelihood, even at power zero. B may
  # have connected them through an earlier split, or C arrived from outside.
  pair = [0. 1. 1.; 0. 0. 1.; 0. 0. 0.]
  samples = [SequenceSample(1,1,2.,DNASeq("A")), SequenceSample(2,3,2.,DNASeq("C"))]
  m = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:3)),[:I,:S,:S],(0,3),
                    (infection=SourceRates([0.,0.,1.],pair),);
                    genetics=GeneticData(JC69(0.25),samples))
  h = History(m.graph,m.initial,m.window,[Event(8,3,:infection,2.)])
  fit = MCMC(m;fixed_paths=Dict(1=>Event[],3=>h.events))
  k = History(m.graph,m.initial,m.window,[Event(5,2,:infection,1.),first(h)])
  A, B, C = EpisodeID(1,0), EpisodeID(2,5), EpisodeID(3,8)
  d = operator_draw(fit,h,[Transmission(C,nothing)])
  via = operator_draw(fit,k,[Transmission(B,A),Transmission(C,B)])
  block = ResampleSources(3)
  limited = ResampleSources(:all;max_assignments=2)
  change = log(1.5) + 1
  @test via.score.epidemic - d.score.epidemic ≈ change
  @test via.score.genetic - d.score.genetic ≈ log(-expm1(-0.5))
  for power in (0.,0.3,1.)
    target = GeneticTarget(power)
    problem = Pathogen._with_target(fit.problem,target)
    work = LikelihoodWorkspace(m)
    # At h the marginal sequence factor is (1/16)^power / 2.
    # At k it is (1/16)^power * (1 + r) / 3.
    r = (-expm1(-0.5))^power
    ratio = (1+r)*2/3
    evidence(x) = logtarget(fit,x;target=target,integrate_sources=:all)
    @test evidence(via) - evidence(d) ≈ change + log(ratio)

    # The trial joint draw chooses the impossible direct parent. The
    # exact sum still accepts a supported alternative up to this cutoff.
    for (u,accepted) in ((0.499ratio,true),(0.501ratio,false))
      rng = ParticleTape([0.1,0.5,u,0.99])
      next = Pathogen._path_accept(rng,work,problem,d,k,log(0.5)-change;source_block=block)
      @test work.outcome === (accepted ? :accepted : :rejected)
      @test next.sources == (accepted ? via : d).sources
      @test next.score ≈ replay(fit,next)
      @test work.genetics.proposed === nothing
    end
    # On rejection, the episode remains but its conditional parent changes.
    for (u,accepted) in ((0.499/ratio,true),(0.501/ratio,false))
      next = Pathogen._path_accept(ParticleTape([0.9,u,0.1]),work,problem,via,h,
                                   log(0.5)+change;source_block=block)
      @test work.outcome === (accepted ? :accepted : :rejected)
      @test next.history.events == (accepted ? h : k).events
      @test last(next.sources) == Transmission(C,nothing)
      @test next.score ≈ replay(fit,next)
      @test work.genetics.proposed === nothing
    end
    # At k there are three possible assignments, beyond this budget.
    # B as parent is drawn with probability 1/3, which cancels the same
    # factor in the target. At h both assignments are still integrated.
    for (u,accepted) in ((0.799r,true),(0.801r,false))
      next = Pathogen._path_accept(ParticleTape([0.2,0.9,u,0.1]),work,problem,d,k,
                                   log(0.4)-change;source_block=limited)
      @test next.sources == (accepted ? via : d).sources
      @test next.score ≈ replay(fit,next)
    end
    refreshed = Pathogen._path_accept(ParticleTape([0.1]),work,problem,via,nothing,0.;
                                       source_block=block)
    @test work.outcome === :infeasible && last(refreshed.sources).source === nothing
    @test refreshed.score ≈ replay(fit,refreshed)
  end
  @test via.sources == [Transmission(B,A),Transmission(C,B)]

  rng = StableRNG(131)
  schedule = Schedule(ConditionalPath(2;source_block=block),
                      ResamplePath(source_block=ResampleSources(:all)))
  @test supports_tempering(schedule)
  @test occursin("source_block",sprint(show,schedule))
  start!(rng,fit;history=h,sources=d.sources)
  iterate!(rng,fit,4,schedule;progress=false)
  @test all(x -> x.score ≈ replay(fit,x), first(fit.markov_chains).draws)
  result = annealed_smc(rng,fit,schedule;history=h,particles=8,powers=(0.,1.),
                        sweeps=1,source_block=block)
  @test all(x -> x.score ≈ replay(fit,x),result.draws)
  @test_throws ArgumentError ResamplePath(source_block=ResampleSources())
  @test_throws ArgumentError ConditionalPath(source_block=ResampleSources((2,3);proposals=3))
  @test_throws ArgumentError apply_move(rng,ConditionalPath(source_block=ResampleSources(4)),
                                        fit.problem,d,LikelihoodWorkspace(m))
  plain = EpidemicModel(TNILM,m.graph,m.population,m.initial,m.window,m.rates)
  @test_throws ArgumentError sampling_plan(MCMC(plain),schedule)
end
