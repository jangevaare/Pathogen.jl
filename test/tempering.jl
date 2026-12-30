struct UnweightedProposal end
struct RejectTemperedMove end
Pathogen.supports_tempering(::RejectTemperedMove) = true
function Pathogen.apply_move(rng, move::RejectTemperedMove, problem, draw, work)
  problem.target.power == 1 || error("An auxiliary update failed")
  return draw
end

function small_ladder(; groups=1, powers=(1,0.4,0), every=2)
  fit, h, external, internal = powered_fixture()
  for j in 1:groups
    start!(StableRNG(817+j),fit;history=h,sources=isodd(j) ? external : internal)
  end
  plan = sampling_plan(fit, (ResampleSources(),))
  return fit, TemperedMCMC(StableRNG(365),fit,plan;powers=powers,swap_every=every)
end

@testset "The genetic exchange preserves the product of two exact distributions" begin
  fit, h, outside, from_a = powered_fixture()
  scores = [replay(fit.problem.model,h,fit.problem.parameters;sources=z) for z in (outside,from_a)]
  # Independent calculation for one mismatch over two branch-days.
  weights(power) = [0.5, (-expm1(-0.5))^power]
  states = [(a,b) for a in 1:2 for b in 1:2]
  for power in (0.,0.3,0.95)
    p = [weights(1)[a]*weights(power)[b] for (a,b) in states]
    p ./= sum(p)
    swap = zeros(4,4)
    for (i,(a,b)) in enumerate(states)
      k = findfirst(==((b,a)),states)
      ratio = Pathogen._exchange_logratio(1.,power,scores[a],scores[b])
      @test exp(ratio) ≈ p[k]/p[i]
      swap[i,k] = min(1,exp(ratio))
      swap[i,i] += 1 - swap[i,k]
    end
    @test p .* swap ≈ transpose(p .* swap)
    @test transpose(swap)*p ≈ p
    # A move changing several other terms still cancels in an exchange.
    other = HistoryScore(47.,-81.,0.,5.,scores[1].genetic)
    @test Pathogen._exchange_logratio(1.,power,other,scores[1]) == 0.
  end
end

@testset "Cold states alone are retained after a complete exchange" begin
  fit, run = small_ladder(groups=2)
  split = deepcopy(run)
  @test run.cold !== fit
  @test all(isempty(mc.draws) for l in run.ladders for mc in l.replicas[2:end])
  @test all(ismissing,tempering_diagnostics(run).exchanges.rate)
  @test run === iterate!(run,0)
  iterate!(run,15;save_every=2)
  iterate!(split,3;save_every=2,distributed=true)
  iterate!(split,12;save_every=2,threaded=true)
  @test_throws ArgumentError iterate!(split,1;distributed=true,threaded=true)
  @test all(mc -> mc.iterations == 0 && length(mc.draws) == 1, fit.markov_chains)
  for (a,b) in zip(run.cold.markov_chains,split.cold.markov_chains)
    @test a.saved_sweeps == b.saved_sweeps == collect(0:2:14)
    @test [d.sources for d in a.draws] == [d.sources for d in b.draws]
    @test [d.score for d in a.draws] == [d.score for d in b.draws]
    @test all(d -> d.score ≈ replay(fit,d),a.draws)
  end
  report = tempering_diagnostics(run)
  @test report.exchanges == tempering_diagnostics(split).exchanges
  @test report.visits == tempering_diagnostics(split).visits
  @test report.exchanges.attempts == [4,3,4,3]
  @test all(report.exchanges.changed .<= report.exchanges.accepted)
  @test report.levels.measurements == fill(7,6)
  @test all(==(15),report.moves.attempts)
  @test nrow(transmission_diagnostics(run.cold).trace) == 14
  snapshot = deepcopy(first(run.cold.markov_chains).draws[2].sources)
  iterate!(run,1;save_every=2)
  for (c,l) in enumerate(run.ladders)
    cold = run.cold.markov_chains[c]
    @test cold === first(l.replicas)
    @test last(cold.draws).sources == cold.current.sources
    @test all(mc -> isempty(mc.draws),l.replicas[2:end])
    @test all(mc -> mc.current.score ≈ replay(fit,mc.current),l.replicas)
  end
  iterate!(run,2;save_every=0)
  @test first(run.cold.markov_chains).draws[2].sources == snapshot
  @test all(mc -> last(mc.saved_sweeps) == 16,run.cold.markov_chains)
end

@testset "Round trips track labels even when states are identical" begin
  fit, _ = small_ladder()
  # All three moves are infeasible, so every proposed exchange is accepted.
  plan = sampling_plan(fit,(JointIntroductions(),))
  run = TemperedMCMC(StableRNG(415),fit,plan;powers=(1,0),swap_every=1)
  iterate!(run,4)
  report = tempering_diagnostics(run)
  @test report.exchanges.attempts == report.exchanges.accepted == [4]
  @test report.exchanges.changed == [0]
  @test report.visits.round_trips == [2,1]
  @test report.levels.sd == [0.,0.]
  @test report.moves.infeasible == [4,4]
end

@testset "Validate powered schedules and stage failures privately" begin
  fit, h, outside, _ = powered_fixture()
  rng = StableRNG(338)
  @test_throws ArgumentError TemperedMCMC(rng,fit)
  start!(rng,fit;history=h,sources=outside)
  for values in ((),(1.,),(0.7,0.1),(1,1,0),(1,0.1,0.2),(1,-0.1),(1,NaN))
    @test_throws ArgumentError TemperedMCMC(rng,fit;powers=values)
  end
  @test_throws ArgumentError TemperedMCMC(rng,fit;swap_every=0)
  @test !supports_tempering(UnweightedProposal())
  @test_throws ArgumentError TemperedMCMC(rng,fit,sampling_plan(fit,(UnweightedProposal(),)))
  base = sampling_plan(fit,(ResampleSources(), RejectTemperedMove()))
  run = TemperedMCMC(rng,fit,base;powers=(1.,0.2), swap_every=1)
  @test_throws ErrorException iterate!(run,2)
  @test first(run.cold.markov_chains).iterations == 0
  @test first(run.cold.markov_chains).current.sources == outside
  @test isempty(tempering_diagnostics(run).moves)
  @test_throws ArgumentError iterate!(run,-1)
  @test_throws ArgumentError iterate!(run,1;save_every=-1)
  iterate!(run.cold,1)
  @test_throws ArgumentError iterate!(run,1)
end

@testset "Joint shifts and path proposals replay at every power" begin
  fit, old = clock_shift_fixture()
  moves = (ShiftEventTime(0.08), ClockShift(:mutation;slope=0.4,width=0.1),
           JointIntroductions(),ReverseTransmission(),ResampleSources(),
           UpdateParameters(covariance=fill(0.005,1,1)))
  plan = sampling_plan(fit,moves)
  run = TemperedMCMC(StableRNG(890),fit,plan; powers=(1.,0.5,0.), swap_every=3)
  iterate!(run,9)
  for mc in first(run.ladders).replicas
    @test replay(fit,mc.current) ≈ mc.current.score
    @test all(d -> d.score ≈ replay(fit,d), mc.draws)
  end
  fit,h,outside,_ = powered_fixture(free_date=true,estimate=true,constrained=true)
  start!(StableRNG(77),fit;history=h,sources=outside)
  plan = sampling_plan(fit,(ConditionalPath(),EventTimeGibbs(),UpdateParameters(),ResampleSources()))
  run = TemperedMCMC(StableRNG(55),fit,plan;powers=(1.,0.),swap_every=2)
  iterate!(run,5)
  for mc in first(run.ladders).replicas
    @test replay(fit,mc.current) ≈ mc.current.score
    @test all(d -> d.score ≈ replay(fit,d), mc.draws)
  end
end

@testset "Spacing pilots preserve endpoints and leave no production draws" begin
  values = (1.,0.5,0.)
  @test Pathogen._space_powers(values,[50,50],[3,3]) == values
  @test Pathogen._space_powers(values,[50,50],[1,49])[2] > 0.5
  @test Pathogen._space_powers(values,[50,50],[49,1])[2] < 0.5
  fit, run = small_ladder(groups=2)
  pilot = tune_tempering(StableRNG(48),fit,run.plan;powers=values,swap_every=1,warmup=2,sweeps=8)
  @test length(pilot.seeds) == 2
  @test pilot.exchanges.attempts == fill(8,4)
  @test pilot.exchanges.left[end-1:end] == collect(pilot.powers[1:2])
  @test first(pilot.powers) == 1 && last(pilot.powers) == 0
  @test all(mc -> mc.iterations == 0, fit.markov_chains)
  @test_throws ArgumentError tune_tempering(fit;swap_every=3,sweeps=4)
  @test_throws ArgumentError tune_tempering(fit;passes=1)
end

@testset "Space powers when a pilot could not exchange across a gap" begin
  # For a unit normal baseline weighted by exp(10βx), the tilted
  # mean of 10x is 100β. The two directed KL divergences sum to
  # 100 times the squared difference in powers.
  b = (1.,0.96,0.93,0.)
  d = Pathogen._power_distances(b,100 .* b)
  @test Float64.(d) ≈ [0.4,0.3,9.3]
  attempts = fill(20,3)
  successes = [18,17,0]
  grid, method = Pathogen._adjust_powers(:auto,b,attempts,successes,d)
  @test method == :distance
  @test collect(grid) ≈ [1.,2/3,1/3,0.]
  classic = Pathogen._space_powers(b,attempts,successes)
  @test Pathogen._adjust_powers(:swaps,b,attempts,successes,d) == (classic,:swaps)
  @test first(Pathogen._adjust_powers(:auto,b,attempts,zeros(Int,3),d)) == grid
  @test last(Pathogen._adjust_powers(:auto,b,attempts,[18,17,1],d)) == :swaps
  @test last(Pathogen._adjust_powers(:distance,b,attempts,[18,17,1],d)) == :distance
  # Shifting log likelihoods by an additive constant changes no distance.
  @test Float64.(d) ≈ Float64.(Pathogen._power_distances(b,100 .* b .- 47000))
  reversed = Pathogen._power_distances(b,[-1.,-3.,-4.,-2.])
  @test ismissing(last(reversed))
  for weak in (reversed,[0.,0.,0.],[1.,2.,0.])
    @test Pathogen._adjust_powers(:auto,b,attempts,successes,weak) == (classic,:swaps)
  end
  # At duplicate means one cost can vanish. Interpolation skips that
  # interval. A result that rounds to a repeated power is never used.
  grid, method = Pathogen._adjust_powers(:distance,b,attempts,successes,[0.,0.,2.])
  @test method == :distance && all(diff(collect(grid)) .< 0)
  tiny = (1.,prevfloat(1.),0.)
  @test Pathogen._redistribute_powers(tiny,[1.,0.],false) == tiny

  fit, run = small_ladder(groups=2)
  @test_throws ArgumentError tune_tempering(fit;spacing=:unsupported)
  # Recreate the first pass independently. The warmup ends on an
  # odd exchange round. First measure the other boundary.
  pilot = tune_tempering(StableRNG(834),fit,run.plan;powers=run.powers,swap_every=1,
                         warmup=3,sweeps=5,spacing=:swaps)
  @test pilot.exchanges.attempts == [4,6,4,6]
  @test pilot.exchanges.adjustment == [:swaps,:swaps,:measure,:measure]
  trace = TemperedMCMC(MersenneTwister(first(pilot.seeds)),fit,run.plan;
                       powers=run.powers,swap_every=1)
  iterate!(trace,3;save_every=0)
  means = zeros(3)
  for _ in 1:5
    iterate!(trace,1;save_every=0)
    for ladder in trace.ladders
      means .+= [mc.current.score.genetic for mc in ladder.replicas] ./ 10
    end
  end
  expected = Pathogen._power_distances(run.powers,means)
  for (a,v) in zip(pilot.exchanges.distance[1:2],expected)
    @test isapprox(coalesce(a,0.),coalesce(v,0.);atol=1.e-7)
  end
  @test all(mc -> mc.iterations == 0 && length(mc.draws) == 1,fit.markov_chains)
end

@testset "Check the exchange probabilities in the spacing illustration" begin
  # The two samples match at 80 sites. Each recipient has outside
  # exposure 25 times the contribution from their common local source.
  F = (1 + 3exp(-0.02*3.5))^80
  function weights(beta)
    p = [F^beta,25.,25.,625.]
    return p ./ sum(p)
  end
  # Directly integrate the acceptance rate over the 16 possible pairs
  # of joint states at two adjacent levels.
  exchange(p,q) = sum(min(p[i]*q[j],p[j]*q[i]) for i in 1:4, j in 1:4)
  grid = (1.,0.8,0.6,0.4,0.2,0.)
  for percentage in (0.15,21.21,63.44)
    p = weights.(grid)
    rates = [exchange(p[i],p[i+1]) for i in 1:5]
    @test isapprox(100 * minimum(rates),percentage;atol=0.005)
    @test rates ≈ [1 - p[i][1] + p[i+1][1] for i in 1:5]
    d = Pathogen._power_distances(grid,log(F) .* first.(p))
    grid, _ = Pathogen._adjust_powers(:distance,grid,fill(100,5),round.(Int,100 .* rates),d)
  end
end

# Make a fixed symmetric clock proposal so that the rejection threshold
# can be computed independently from the two dated bases.
@testset "The same schedule runs at the posterior and intermediate powers" begin
  fit,h,outside,_ = powered_fixture()
  rng = StableRNG(7669)
  schedule = Schedule(ResampleSources())
  @test supports_tempering(schedule)
  @test !supports_tempering(Schedule(UnweightedProposal()))
  start!(rng,fit;history=h,sources=outside)
  iterate!(rng,fit,2,schedule)
  run = TemperedMCMC(rng,fit,schedule;powers=(1.,0.),swap_every=1)
  iterate!(run,2)
  particles = annealed_smc(rng,fit,schedule;particles=4,powers=(0.,1.))
  @test all(d -> d.score ≈ replay(fit,d),particles.draws)
  @test all(d -> d.score ≈ replay(fit,d),first(run.cold.markov_chains).draws)
  @test first(fit.markov_chains).iterations == 2
end
