@testset "Check a few parent pairs against all four assignments" begin
  fit, d, factor = source_block_fixture()
  m, h = fit.problem.model, d.history
  move = ResampleSources((3,4); proposals=1)
  @test occursin("proposals=1",Pathogen._move_name(move))
  @test_throws ArgumentError ResampleSources((3,4);proposals=1,max_assignments=9)
  @test_throws ArgumentError ResampleSources((3,4,5);proposals=1)
  @test_throws ArgumentError ResampleSources((3,4);proposals=-1)
  @test_throws ArgumentError ResampleSources((3,4);proposals=typemax(Int))

  # External pressure is sqrt(F) times as large as the local rate.
  # With probability 1/2 propose the shared source, otherwise propose
  # independent parents. An outside introduction is never a shared host.
  p = [sqrt(factor),1.] ./ (sqrt(factor)+1)
  b = p ./ 2 .+ 0.25
  pairs = [(1,1),(1,2),(2,1),(2,2)]
  base = [p[i]*p[j] for (i,j) in pairs]
  q = [b[i]*b[j]/2 + (i == j == 2 ? 0.5 : 0.) for (i,j) in pairs]
  likelihood = [1.,1.,1.,factor] ./ 16.0^8
  target(beta) = base .* likelihood.^beta
  origin = (nothing,EpisodeID(1,0))
  draw(i,j) = operator_draw(fit,h,[Transmission(d.sources[1].child,origin[j]),
                                  Transmission(d.sources[2].child,origin[i])])
  # Every pair can be forced through the independent component.
  proposal(i,j) = [0.75,i==1 ? 0.1 : 0.9,j==1 ? 0.1 : 0.9]
  drawers = [draw(i,j) for (i,j) in pairs]
  uniforms = [proposal(i,j) for (i,j) in pairs]
  for (beta,next) in ((0.,0.),(0.4,0.4),(1.,1.),(0.,0.4),(0.4,1.))
    flow = zeros(4,4)
    for i in 1:4, j in 1:4
      current = drawers[i]
      rng = ParticleTape(copy(uniforms[j]))
      table = Pathogen._source_table(move,m,current;rng=rng)
      @test table.candidates == unique([pairs[i],pairs[j]])
      _,_,inc = Pathogen._integrated_step!([0.],[current],[table],(powers=(beta,next),),1,beta)
      norm = Pathogen._source_logmass(table,next)
      for (r,pair) in enumerate(table.candidates)
        k = findfirst(==(pair),pairs)
        prob = exp(Pathogen._row_logweight(table,next,r)-norm)
        flow[i,k] += target(beta)[i]*q[j]*exp(inc)*prob
      end
    end
    # At equal powers this checks detailed balance. At different
    # powers it checks the unnormalized mass arriving at every network.
    @test all(flow .> 0)
    @test vec(sum(flow,dims=1)) ≈ target(next)
    if beta == next
      @test flow ≈ transpose(flow)
    end
  end

  # At initialization both candidates must be fresh. Discard the
  # original pair's correction even if those links had other proposals.
  for i in 1:4, j in 1:4, mix in (0.,1.)
    rng = ParticleTape([0.25,0.8,uniforms[i]...,uniforms[j]...,0.1])
    kept, w = Pathogen._initial_particle(rng,fit,h,nothing,mix,LikelihoodWorkspace(m),move)
    @test exp(w - d.score.epidemic) ≈ (base[i]/q[i]+base[j]/q[j])/2
    @test kept.score ≈ replay(fit,kept)
  end
  # Two of three proposals are identical, so they count twice.
  triple = ResampleSources((3,4);proposals=2)
  tape = ParticleTape([uniforms[4]...,uniforms[4]...])
  table = Pathogen._source_table(triple,m,d;rng=tape)
  @test table.candidates == [pairs[1],pairs[4]]
  @test exp.(table.logprob) ≈ [base[1]/q[1],2base[4]/q[4]] ./ 3
  # Copies of one particle draw independently from that same table.
  table = Pathogen._source_table(move,m,d;rng=ParticleTape(copy(uniforms[4])))
  copies = [d,d]
  Pathogen._restore_blocks!(ParticleTape([0.,0.99]),fit,copies,[table],[1,1],1.)
  @test copies[1].sources == drawers[1].sources && copies[2].sources == drawers[4].sources
  @test all(x -> x.score ≈ replay(fit,x),copies)
end

@testset "Reject an unsupported pool before adding the sequences" begin
  # The first transmission and the two samples are simultaneous.
  # Only source 2 is compatible with the mismatch at that moment.
  seq = [SequenceSample(1,1,1.,DNASeq("A")),SequenceSample(2,3,1.,DNASeq("C"))]
  pair = zeros(4,4)
  pair[1:2,3:4] .= 1.
  model = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:4)),[:I,:I,:S,:S],(0.,3.),
                        (infection=SourceRates(0.,pair),);genetics=GeneticData(JC69(0.1),seq))
  h = History(model.graph,model.initial,model.window,[Event(9,3,:infection,1.),Event(5,4,:infection,2.)])
  fit = MCMC(model;fixed_paths=h)
  move = ResampleSources((3,4);proposals=1)
  # Original assignment (2,2) is valid. Propose (1,1) and (1,2).
  tape = ParticleTape([0.75,0.75, 0.75,0.1,0.1, 0.75,0.1,0.9])
  @test Pathogen._initial_particle(tape,fit,h,nothing,0.,LikelihoodWorkspace(model),move) === nothing
  # Original assignment (1,1) is invalid. The second candidate (2,1)
  # has p/q=2. The first gets zero weight and counts in the divisor.
  tape = ParticleTape([0.1,0.1, 0.75,0.1,0.1, 0.75,0.9,0.1, 0.1])
  state, w = Pathogen._initial_particle(tape,fit,h,nothing,0.,LikelihoodWorkspace(model),move)
  @test state.sources[1].source == EpisodeID(2,0)
  @test state.score ≈ replay(fit,state)
  @test w ≈ state.score.epidemic
end

@testset "Apply pair proposals to chains and particles" begin
  rng = StableRNG(8312)
  fit, d, _ = source_block_fixture()
  m = fit.problem.model
  work = LikelihoodWorkspace(m)
  move = ResampleSources((3,4);proposals=1)
  exact = ResampleSources((3,4);proposals=3)
  # All four choices fit the larger budget. This path uses one variate.
  tape = ParticleTape([0.9])
  x = apply_move(tape,exact,fit.problem,d,work)
  @test x.score ≈ replay(fit,x)
  @test x.sources != d.sources
  work = LikelihoodWorkspace(m)
  # The first update keeps the incumbent. Clear the proposal cache
  # before the following move, which chooses the other common source.
  for u in (0.,0.99)
    tape = ParticleTape([0.75,0.9,0.9,u])
    x = apply_move(tape,move,fit.problem,d,work)
    @test (x === d) == iszero(u)
    @test x.score ≈ replay(fit,x)
    @test work.genetics.proposed === nothing
  end
  @test all(t -> t.source === nothing, d.sources)

  for group in (move, exact, ResampleSources((3,4);episodes=(1,2),proposals=1))
    run = annealed_smc(rng,fit,sampling_plan(fit,(move,));history=d.history,
                       particles=8,sweeps=1,source_block=group)
    @test all(run.stages.pooled .== (group === move ? 8 : 0))
    @test all(run.stages.summed .== (group === exact ? 8 : 0))
    @test all(x -> x.score ≈ replay(fit,x),run.draws)
    @test_throws ArgumentError particle_estimate(x -> 1.,run;source_block=move)
  end
  for individual in (d, x)
    start!(rng,fit;history=d.history,sources=individual.sources)
  end
  chains = TemperedMCMC(rng,fit,sampling_plan(fit,(move,));powers=(1.,0.3,0.),swap_every=1)
  iterate!(chains,3)
  @test all(a.score ≈ replay(fit,a) for mc in chains.cold.markov_chains for a in mc.draws)

  study = three_person_clock_study()
  group = ResampleSources((2, 3); proposals=2)
  run = annealed_smc(rng, study; particles=6, powers=(0., 0.2, 1.), sweeps=1, source_block=group)
  @test all(run.stages.pooled .> 0)
  for draw in run.draws
    @test draw.components ≈ logtarget(study, draw.state; components=true).components
  end

  # A person can recover and be infectious again. Episodes of person 1
  # on either side of the recovery are distinct possible parents.
  tn, history, _ = introduction_recurrence()
  group = ResampleSources((5,5);episodes=(1,2),proposals=1)
  choices = Pathogen._source_choices(group,tn.problem.model,history)
  q = Pathogen._pair_proposal(choices.options)
  @test [first(choices.options[1][i]) for (i,j) in q.shared] == [EpisodeID(2,0),EpisodeID(3,0)]
  @test all(first(choices.options[1][i]) == first(choices.options[2][j]) for (i,j) in q.shared)
  # Use the same stream to check the component choice, without relying
  # on a specific sequence of sampled indices across Julia versions.
  shared = Set{Tuple{Int,Int}}()
  for seed in 1:32
    control = StableRNG(seed)
    rand(control) < 0.5 || continue
    pair = Pathogen._propose_pair(StableRNG(seed),q)
    @test pair == rand(control,q.shared)
    push!(shared,pair)
  end
  @test shared == Set(q.shared)
  direct = apply_move(ParticleTape([0.,0.]),group,tn.problem,history,LikelihoodWorkspace(tn.problem.model))
  @test direct.score ≈ replay(tn,direct)
  @test all(t -> t.child.individual != 5 || t.source === nothing,direct.sources)

  # Outside is possible at both times. The only host in common
  # has different infections, so there is no shared-source component.
  logs = [Pathogen._SourceLog[nothing => log(0.75),EpisodeID(1,id) => log(0.25)]
          for id in (0,200)]
  proposal = Pathogen._pair_proposal(logs)
  @test isempty(proposal.shared)
  @test exp(Pathogen._pair_logq(proposal,logs,(1,2))) ≈ 0.625*0.375
  @test Pathogen._propose_pair(ParticleTape([0.5,0.9]),proposal) == (1,2)
end
