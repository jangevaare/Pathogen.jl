# C and D have identical samples at eight independent sites. If they
# share a parent, the total branch length between samples is 3.5 days.
function source_block_fixture(; outside=true)
  both = (1+3exp(-3.5 * 0.02))^8
  ratio = sqrt(both)
  pair = zeros(4,4)
  pair[1,3:4] .= 1.
  outside || (pair[2,3:4] .= 1.)
  samples = [SequenceSample(11,3,3.,DNASeq("AAAAAAAA")),
             SequenceSample(12,4,3.5,DNASeq("AAAAAAAA"))]
  rates = (infection=SourceRates(outside ? ratio : 0.,pair),)
  model = EpidemicModel(PhyloILM,SI,Population(DataFrame(id=1:4)),[:I,:I,:S,:S],(0,4),
                        rates; genetics=GeneticData(JC69(0.02),samples))
  h = History(model.graph,model.initial,model.window,[Event(72,3,:infection,1.5),
                                                       Event(63,4,:infection,2.5)])
  fit = MCMC(model;hidden=Int[])
  origin = outside ? nothing : EpisodeID(2,0)
  links = [Transmission(EpisodeID(4,63),origin),Transmission(EpisodeID(3,72),origin)]
  return fit, operator_draw(fit,h,links), both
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
