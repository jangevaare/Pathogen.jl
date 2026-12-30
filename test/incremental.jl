using SparseArrays

@testset "Incremental replay follows sparse, dense and local risk changes" begin
  n = 6
  pop = Population(DataFrame(id=1:n))
  graph = DiseaseGraph([:S, :mild, :severe], [
    Transition(:onset, :S, :mild; acquisition=true),
    Transition(:worsen, :mild, :severe),
    Transition(:recover, :severe, :S),
    Transition(:clear, :mild, :S)
  ]; infectious=[:mild, :severe])
  initial = [:mild, :S, :S, :S, :S, :S]
  h = History(graph, initial, (0, 4), [
    Event(1, 2, :onset, 0.2), Event(2, 1, :worsen, 0.5),
    Event(3, 3, :onset, 0.7), Event(4, 1, :recover, 1.2),
    Event(5, 1, :onset, 1.5), Event(6, 2, :clear, 2.0),
    Event(7, 4, :onset, 2.5), Event(8, 3, :worsen, 3.0)
  ])
  support = [[2,3], [1], [1,2], [2,3], [1,3], Int[]]
  dense = [j in support[i] ? i/(j+1) : 0.0 for j=1:n, i=1:n]
  lazy(p, pop, i, j, s, t) = dense[j, i]
  severe(p, pop, i, j, s, t) = t * (s[j] === :severe ? 3 : 1) * dense[j, i]
  spark(p, pop, i, s, t) = p.ϵ * i * t
  model(rate) = EpidemicModel(ILM, graph, pop, initial, h.window,
    (onset=rate, worsen=0.6, recover=0.25, clear=fill(0.1, n)); changes=[0.7, 1.7])
  p = (ϵ=0.02,)
  m = model(SourceRates(LocalRate(spark), dense))
  work = LikelihoodWorkspace(m)
  static = (SourceRates(LocalRate(spark), sparse(dense)),
            SourceRates(LocalRate(spark), LocalRate(lazy); candidates=support),
            SourceRates(LocalRate(spark), LocalRate(lazy)), m.rates.onset)
  expected = replay(m, h, p).epidemic
  for rate in static
    spec = model(rate)
    @test replay(spec, h, p; workspace=work, incremental=true).epidemic ≈ expected
    @test replay(spec, h, p).epidemic ≈ expected
  end
  for rate in (SourceRates(LocalRate(spark), LocalRate(severe); candidates=support),
               SourceRates(LocalRate(spark), LocalRate(severe)),
               SourceRates(spark, severe), LocalRate(spark), 0.7)
    spec = model(rate)
    for history in (h, retime(h, 6, 1.6), History(graph, initial, h.window)), scale in (0.02, 0.05)
      params = (ϵ=scale,)
      ref = replay(spec, history, params)
      @test replay(spec, history, params; workspace=work, incremental=true).epidemic ≈ ref.epidemic
    end
  end
  # Undeclared dependencies invalidate the global rates.
  global_rate(p, pop, i, s, t) = count(==(:mild), s) + 0.1 * t
  spec = model(global_rate)
  @test !Pathogen._has_local_rates(spec)
  @test replay(spec, h; incremental=true) == replay(spec, h)
  # Sparse support indexes all nonzero pairs, including inactive ones.
  spec = model(first(static))
  replay(spec, h, p; incremental=true, workspace=work)
  @test work.updates.reverse[1][1] == [2,3,5]
  @test work.updates.reverse[1][3] == [1,4,5]
end

@testset "Pooled factors, self exclusion, and a departing dominant source" begin
  pop = Population(DataFrame(id=1:4))
  graph = DiseaseGraph(:SIS)
  initial = [:I, :I, :S, :S]
  h = History(graph, initial, (0, 4), [Event(1, 1, :recover, 1e-20),
    Event(2, 3, :acquire, 1.0), Event(3, 2, :recover, 2.5)])
  sources = [1e20, 0.25, 0.5, 0.75]
  recipients = [0.1, 1.0, 2.0, 0.3]
  dense = sources * transpose(recipients)
  spec(r) = EpidemicModel(ILM, graph, pop, initial, h.window,
                          (acquire=SourceRates(0.01, r), recover=0.5))
  expected = replay(spec(dense), h)
  for pair in (dense, sparse(dense), FactorizedRates(recipients,sources))
    m = spec(pair)
    work = LikelihoodWorkspace(m)
    @test replay(m, h; incremental=true, workspace=work).epidemic ≈ expected.epidemic
    @test work.updates.pooled[1] == (pair isa FactorizedRates)
    @test Pathogen._table_total(work.updates) ≈ 0.5 + 3*0.01 + 0.5*(0.1 + 1.0 + 0.3)
  end
  source_graph = DiseaseGraph([:carrier, :removed],
    [Transition(:acquire, :carrier, :removed; acquisition=true)]; infectious=[:carrier])
  m = EpidemicModel(ILM, source_graph, pop, fill(:carrier, 4), (0, 1),
    (acquire=SourceRates(0.0, FactorizedRates([1.0,0.0,0.0,0.0],sources)),))
  h = History(source_graph, m.initial, m.window)
  @test replay(m, h; incremental=true).epidemic == -1.5
end

@testset "No residual transmission when the last source leaves" begin
  graph = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  initial = [:I, :I, :S]
  path = [Event(1, 1, :recover, 0.1), Event(2, 2, :recover, 0.2)]
  weights = [0.0 0.0 0.1; 0.0 0.0 0.2; 0.0 0.0 0.0]
  for pair in (weights, sparse(weights), FactorizedRates([0, 0, 1], [0.1, 0.2, 0.0]))
    m = EpidemicModel(ILM, graph, pop, initial, (0, 1),
                      (acquire=SourceRates(0.0, pair), recover=0.5))
    work = LikelihoodWorkspace(m)
    h = History(graph, initial, m.window, path)
    @test replay(m, h; incremental=true, workspace=work).epidemic ≈ replay(m, h).epidemic
    @test Pathogen._table_total(work.updates) == 0.0
    extra = History(graph, initial, m.window, [path; Event(3, 3, :acquire, 0.5)])
    @test replay(m, extra; incremental=true).epidemic == -Inf
  end
end

@testset "Several departures cannot create a source" begin
  # Each successive source has about one ten-millionth the previous
  # weight. The fourth person stays infectious but cannot infect anyone.
  graph = DiseaseGraph(SIR)
  pop = Population(DataFrame(id=1:5))
  initial = [:I,:I,:I,:I,:S]
  path = [Event(i, i, :removal, t) for (i,t) in enumerate((1e-22,1e-15,1e-8))]
  source = 2.0^60 .* [1.0,1e-7,1e-14,0.0,0.0]
  recipient = [0.0,0.0,0.0,0.0,1.0]
  matrix = source * transpose(recipient)
  h = History(graph, initial, (0,1), path)
  extra = History(graph, initial, h.window, [path; Event(4,5,:infection,0.1)])
  for pair in (matrix, sparse(matrix), FactorizedRates(recipient,source)), spark in (0.0,1e-18)
    model = EpidemicModel(ILM, graph, pop, initial, h.window,
      (infection=SourceRates(spark, pair), removal=[1e22,1e15,1e8,0.0,0.0]))
    work = LikelihoodWorkspace(model)
    @test replay(model,h; incremental=true, workspace=work) ≈ replay(model,h)
    @test Pathogen._table_total(work.updates) == spark
    fast = replay(model,extra; incremental=true).epidemic
    if iszero(spark)
      @test fast == replay(model,extra).epidemic == -Inf
    else
      @test isfinite(fast) && fast ≈ replay(model,extra).epidemic
    end
  end
end

@testset "Exposure updates near the largest finite total" begin
  # The total just after progression is exactly floatmax. Rounding the
  # two changing recipients together can overflow a running sum first.
  u = 2.0^970
  outside = [floatmax(Float64) - 8u, u, 2u, 0.0]
  weights = zeros(4,4)
  weights[4,2], weights[4,3] = u, 4u
  rates = (exposure=SourceRates(outside, weights), infection=1.0, removal=0.0)
  pop = Population(DataFrame(id=1:4))
  model = EpidemicModel(ILM, SEIR, pop, [:S,:S,:S,:E], (-1,1), rates; conditioning=:first_event)
  h = History(model.graph, model.initial, model.window, [Event(1,4,:infection,0.0)])
  work = LikelihoodWorkspace(model)
  score = replay(model, h; workspace=work, incremental=true)
  @test isfinite(score.epidemic) && score ≈ replay(model, h)
  # Legacy scoring stops at this jump. Give the post-jump state positive
  # follow-up to exercise both its total and its survival contribution.
  follow = EpidemicModel(ILM, SEIR, pop, model.initial, (-1e-308,1e-308), rates)
  observed = History(follow.graph, follow.initial, follow.window, h.events)
  check = replay(follow, observed; workspace=work, incremental=true)
  @test isfinite(check.epidemic) && check ≈ replay(follow, observed)
  @test Pathogen._table_total(work.updates) == floatmax(Float64)

  unit = floatmax(Float64) - prevfloat(floatmax(Float64))
  # Full replay must also tolerate overflow before the final rounding.
  pressure = [floatmax(Float64) - 2unit, 0.5unit, 1.5unit]
  pop = Population(DataFrame(id=1:3))
  direct = EpidemicModel(ILM, SI, pop, fill(:S, 3), (0, 1e-308), (infection=pressure,))
  empty = History(direct.graph, direct.initial, direct.window)
  @test replay(direct, empty).epidemic == -floatmax(Float64) * 1e-308
  @test replay(direct, empty; incremental=true) ≈ replay(direct, empty)

  # The leading sum of these external rates rounds up by 3/4 of a
  # unit. The pool adds exactly that much, for a total of floatmax.
  a = 2.0^485
  factors = FactorizedRates([0.0, 1.5a, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, a])
  outside = [floatmax(Float64) - 3unit, 0.75unit, 0.75unit, 0.75unit, 0.0]
  pooled = EpidemicModel(ILM, SI, Population(DataFrame(id=1:5)), [:S, :S, :S, :S, :I],
                         (0, 1e-308), (infection=SourceRates(outside, factors),))
  empty = History(pooled.graph, pooled.initial, pooled.window)
  score = replay(pooled, empty; incremental=true)
  @test score.epidemic == -floatmax(Float64) * 1e-308
  @test score ≈ replay(pooled, empty)
  simulated = simulate!(StableRNG(312), Simulation(pooled))
  @test isfinite(sum(replay(pooled, simulated.history)))

  # The two donor weights sum to a after rounding. Their actual combined
  # contribution is just below half a unit at the acquisition.
  sources = [0.0, prevfloat(a), 2.0^431]
  pressure_rate = SourceRates(floatmax(Float64), FactorizedRates(a, sources))
  rounded = EpidemicModel(ILM, SI, pop, [:S, :I, :I], (0, 1e-308), (infection=pressure_rate,))
  path = History(rounded.graph, rounded.initial, rounded.window, [Event(1, 1, :infection, 5e-309)])
  @test isfinite(sum(replay(rounded, path)))
  @test replay(rounded, path; incremental=true) ≈ replay(rounded, path)

  # The incoming contribution is half a unit. Adding it to the rounded
  # previous hazard overflows, while the full sum still rounds to floatmax.
  weights = zeros(3, 3)
  weights[2, 1], weights[3, 1] = 1.75unit, 0.5unit
  rates = (exposure=SourceRates([pressure[1], 0.0, 0.0], weights), infection=1.0, removal=0.0)
  model = EpidemicModel(ILM, SEIR, pop, [:S, :I, :E], (0, 1e-308), rates)
  h = History(model.graph, model.initial, model.window, [Event(3, 3, :infection, 5e-309)])
  @test isfinite(sum(replay(model, h)))
  @test replay(model, h; incremental=true) ≈ replay(model, h)
end

@testset "An isolated jump updates its affected neighbours only" begin
  n = 50
  pop = Population(DataFrame(id=1:n))
  graph = DiseaseGraph(:SIS)
  initial = fill(:S, n)
  h = History(graph, initial, (0, 1), [Event(i, i, :acquire, i/(n+1)) for i in 1:25])
  calls = Ref(0)
  function pair(p, pop, i, j, s, period)
    calls[] += 1
    return 0.03
  end
  candidates = [i == 1 ? Int[] : [i-1] for i in 1:n]
  model = EpidemicModel(ILM, graph, pop, initial, h.window,
    (acquire=SourceRates(0.1, LocalRate(pair); candidates=candidates), recover=0.25))
  ref = replay(model, h)
  full = calls[]
  calls[] = 0
  fast = replay(model, h; incremental=true)
  @test fast.epidemic ≈ ref.epidemic
  @test calls[] <= full
  # A dense lazy kernel with all positive pairs also avoids a fresh pair sum.
  model = EpidemicModel(ILM, graph, pop, initial, h.window,
    (acquire=SourceRates(0.1, LocalRate(pair)), recover=0.25))
  calls[] = 0
  ref = replay(model, h)
  full = calls[]
  calls[] = 0
  fast = replay(model, h; incremental=true)
  @test fast.epidemic ≈ ref.epidemic
  @test calls[] < full ÷ 5
end

@testset "No rate evaluations after follow-up" begin
  g, initial, window = DiseaseGraph(:SIS), [:S], (0.,1.)
  pop = Population(DataFrame(id=[1]))
  for convention in (:fixed,:first_event)
    unused = LocalRate((args...) -> error("outside follow-up"); parameters=())
    m = EpidemicModel(ILM,g,pop,initial,window,(acquire=1.0,recover=unused);
                      conditioning=convention)
    h = History(g,initial,window,[Event(7,1,:acquire,1.0)])
    direct = replay(m,h).epidemic
    @test replay(m,h;incremental=true).epidemic == direct
    @test prepare_rates(m,h;backend=:table)(NamedTuple()) == direct
    if convention === :first_event
      m0 = EpidemicModel(ILM,g,pop,initial,window,(acquire=unused,recover=unused);
                         conditioning=convention)
      empty = History(g,initial,window)
      @test replay(m0,empty;incremental=true).epidemic == 0.
      @test prepare_rates(m0,empty;backend=:table)(NamedTuple()) == 0.
    end
  end
end

@testset "Exit sampling follows the occupied slots in transition order" begin
  pop = Population(DataFrame(id=1:4))
  m = ILM(pop,SIR(SourceRates(1.,zeros(4,4)),2.);initial=[:I,:S,:I,:R],window=(0.,2.))
  work = LikelihoodWorkspace(m)
  table = Pathogen._configure!(work.updates,m)
  Pathogen._fill_table!(table,m,(;),work,1)
  @test table.slots == [0.,1.,0.,0.,2.,0.,2.,0.]
  rng, reference = StableRNG(15), StableRNG(15)
  for _ in 1:50
    u = 5 * rand(reference)
    expected = u < 1 ? (2,1) : u < 3 ? (1,2) : (3,2)
    @test Pathogen._draw_table_exit(rng,table,m,(;),work.states,1,5.) == expected
  end
  # Simulate the threshold just above all rounded slots.
  total = nextfloat(5. / rand(reference))
  @test Pathogen._draw_table_exit(rng,table,m,(;),work.states,1,total) == (3,2)
end

@testset "Pooled susceptibility follows eligibility even with no external rate" begin
  pop = Population(DataFrame(id=1:4))
  pair = FactorizedRates([0.1,1.5,0.3,0.4],[2.,0.25,0.5,0.75])
  m = ILM(pop,SIS(SourceRates(0.,pair),0.5);initial=[:I,:S,:S,:S],window=(0.,3.))
  h = History(m,[Event(2,:S=>:I,0.2),Event(2,:I=>:S,0.7),Event(2,:S=>:I,1.1)])
  @test replay(m,h;incremental=true).epidemic ≈ replay(m,h).epidemic
  work = LikelihoodWorkspace(m)
  table = Pathogen._configure!(work.updates,m)
  Pathogen._fill_table!(table,m,(;),work,1)
  rate() = Pathogen._table_rate(table,m,(;),work.states,1,2,1)
  @test rate() == 3.
  for (event,expected) in zip(h,(0.,3.,0.))
    Pathogen._table_jump!(table,m,(;),work.states,1,event.individual,transition(m.graph,event.transition))
    @test rate() == expected
  end
end

@testset "Grouped exit draws match a full scan after eligibility changes" begin
  n = 529 # partial last group in both columns
  pop = Population(DataFrame(id=1:n))
  initial = [i%10 == 0 ? :I : :S for i in 1:n]
  pair = sparse([n;1:n-1],1:n,fill(0.25,n),n,n)
  factors = FactorizedRates(range(0.,1.;length=n),fill(0.02,n))
  for r in (0.1,SourceRates(0.2,pair),SourceRates(0.,factors))
    m = ILM(pop,SIS(r,0.4);initial,window=(0.,4.))
    work = LikelihoodWorkspace(m)
    table = Pathogen._configure!(work.updates,m)
    rng, ref = StableRNG(121), StableRNG(121)
    for period in (1,2)
      Pathogen._fill_table!(table,m,(;),work,period;sampling=true)
      @test table.blocks !== nothing
      for _ in 1:40
        total = Pathogen._table_total(table)
        i,k = Pathogen._draw_table_exit(rng,table,m,(;),work.states,period,total)
        # Check the same uniform against a direct cumulative total in
        # transition-major order, including pooled and zero exits.
        rates = [Pathogen._table_rate(table,m,(;),work.states,period,j,b)
                 for j in 1:n, b in 1:2]
        @test total ≈ sum(rates)
        target = rand(ref)*total
        @test findfirst(>(target),cumsum(vec(rates))) == (k-1)*n+i
        Pathogen._table_jump!(table,m,(;),work.states,period,i,m.graph.transitions[k])
      end
    end
    Pathogen._fill_table!(table,m,(;),work,1)
    @test table.blocks === nothing
  end
end

@testset "An exit group can lose a dominant rate while the total stays large" begin
  n = 513
  rates = zeros(n)
  rates[[1,2,129]] = [1.e28,1.e-12,1.e28]
  m = ILM(Population(DataFrame(id=1:n)),SI(rates);initial=fill(:S,n),window=(0.,1.))
  work = LikelihoodWorkspace(m)
  table = Pathogen._configure!(work.updates,m)
  Pathogen._fill_table!(table,m,(;),work,1;sampling=true)
  for i in (1,129)
    Pathogen._table_jump!(table,m,(;),work.states,1,i,only(m.graph.transitions))
    @test Pathogen._value(table.blocks.base[1,1].sum) == 1.e-12
  end
  @test Pathogen._table_total(table) == 1.e-12
  @test Pathogen._draw_table_exit(StableRNG(122),table,m,(;),work.states,1,1.e-12) == (2,1)
end
