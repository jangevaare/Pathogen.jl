struct ShiftTestRNG <: AbstractRNG
  quantile::Float64
end
Random.rand(rng::ShiftTestRNG) = rng.quantile

@testset "Event batch settings" begin
  defaults = Pathogen.BatchedEventMoves()
  @test defaults.σ == 1.0
  @test !defaults.shift
  @test Pathogen._event_batch_count(defaults, 0) == 0
  @test Pathogen._event_batch_count(defaults, 8) == 1
  @test Pathogen._event_batch_count(Pathogen.BatchedEventMoves(batches=10), 5) == 5
  @test Pathogen._event_batch_count(Pathogen.BatchedEventMoves(batches=0), 5) == 0

  capped = Pathogen.BatchedEventMoves(0.4; batches=0, batch_size=3, shift=true)
  @test capped.σ == 0.4 && capped.shift
  @test Pathogen._event_batch_count(capped, 0) == 0
  @test Pathogen._event_batch_count(capped, 2) == 1
  @test Pathogen._event_batch_count(capped, 9) == 3
  @test Pathogen._event_batch_count(capped, 10) == 4
  @test_throws ArgumentError Pathogen.BatchedEventMoves(-1.0)
  @test_throws ArgumentError Pathogen.BatchedEventMoves(Inf)
  @test_throws ArgumentError Pathogen.BatchedEventMoves(NaN)
  @test_throws ArgumentError Pathogen.BatchedEventMoves(batches=-1)
  @test_throws ArgumentError Pathogen.BatchedEventMoves(batch_size=0)
  @test_throws ArgumentError Pathogen.BatchedEventMoves(batch_size=2.5)
end

@testset "Uniform offset at any starting point" begin
  # A finite removal of an initial case is the only jump. Its event-rate
  # fraction is constant, so the date must be uniform on [3, 4.5].
  obs = EventObservations{SIR}([-Inf, -Inf, NaN], [5.0, -Inf, NaN])
  extents = EventExtents{SIR}(1.0, (0.5, 2.0))
  for start in (3.0, 3.25, 4.5)
    events = Events{SIR}([-Inf, -Inf, NaN], [start, -Inf, NaN])
    lower, upper = Pathogen._shift_bounds(events, extents, obs)
    @test (lower, upper) == (3.0 - start, 4.5 - start)
    for u in (0.125, 0.5, 0.875)
      shifted = Pathogen._shift_events(ShiftTestRNG(u), events, extents, obs)
      @test shifted !== events
      @test shifted.removal[1] == 3.0 + 1.5u
      @test isequal(shifted.infection, obs.infection)
      @test shifted.removal[2] == -Inf && isnan(shifted.removal[3])
      offset = shifted.removal[1] - start
      @test Pathogen._shift_bounds(shifted, extents, obs) == (lower - offset, upper - offset)
    end
    @test events.removal[1] == start
  end
end

@testset "Absolute windows and missing dates" begin
  # A finite exposure can survive the replay without a later infectious onset.
  extents = EventExtents{SEIR}(1.0, 1.0, 2.0)
  obs = EventObservations{SEIR}([-Inf, NaN, 3.0, NaN], [5.0, NaN, 6.0, NaN])
  events = Events{SEIR}([-Inf, 1.0, 2.0, NaN], [-Inf, NaN, 2.5, NaN], [4.0, NaN, 5.0, NaN])
  @test Pathogen._shift_bounds(events, extents, obs) == (-0.5, 0.5)
  shifted = Pathogen._shift_events(ShiftTestRNG(0.75), events, extents, obs)
  @test shifted.exposure[2] == 1.25
  @test isnan(shifted.infection[2])
  @test shifted.infection[3] - shifted.exposure[3] == 0.5

  # Detection constrains a latent removal even without its own observation.
  extents = EventExtents{SIR}(2.0, 2.0)
  obs = EventObservations{SIR}([2.0], [NaN])
  events = Events{SIR}([1.0], [2.125])
  @test Pathogen._shift_bounds(events, extents, obs) == (-0.125, 1.0)
  shifted = Pathogen._shift_events(ShiftTestRNG(0.25), events, extents, obs)
  @test shifted.infection == [1.15625] && shifted.removal == [2.28125]

  # With missing detection there is no additional observation lower bound.
  obs = EventObservations{SIR}([NaN], [3.0])
  @test Pathogen._shift_bounds(events, extents, obs) == (-1.125, 0.875)
end

@testset "Degenerate offset windows and floating-point ties" begin
  obs = EventObservations{SI}([1.0])
  events = Events{SI}([1.0])
  rng = MersenneTwister(28)
  saved_rng = copy(rng)
  @test Pathogen._shift_events(rng, events, EventExtents{SI}(0.0), obs) === events
  @test Pathogen._shift_events(rng, events, EventExtents{SI}(Inf), obs) === events
  missing_events = Events{SI}([-Inf, NaN])
  missing_obs = EventObservations{SI}([-Inf, NaN])
  @test Pathogen._shift_events(rng, missing_events, EventExtents{SI}(1.0), missing_obs) === missing_events
  @test rand(rng) == rand(saved_rng)

  tiny = 4eps(1.0)
  shifted = Pathogen._shift_events(ShiftTestRNG(0.75), events, EventExtents{SI}(tiny), obs)
  @test shifted.infection == [prevfloat(1.0, 2)]

  tied = Events{SI}([1.0, 1.0])
  obs = EventObservations{SI}([2.0, 2.0])
  shifted = Pathogen._shift_events(ShiftTestRNG(0.75), tied, EventExtents{SI}(2.0), obs)
  @test shifted.infection == [1.5, 1.5]
  close_dates = Events{SI}([1e-8, 2e-8])
  wide_obs = EventObservations{SI}([1e10, NaN])
  @test Pathogen._shift_events(ShiftTestRNG(0.75), close_dates, EventExtents{SI}(2e10), wide_obs) === close_dates
  short_gap = Events{SI}([0.0, 1.5])
  wide_obs = EventObservations{SI}([2e16, 2e16])
  @test Pathogen._shift_events(ShiftTestRNG(0.75), short_gap, EventExtents{SI}(2e16), wide_obs) === short_gap
  exposed = Events{SEI}([1.0], [1.1])
  wide_obs = EventObservations{SEI}([2e15])
  extents = EventExtents{SEI}((0.09, 0.11), 4e15)
  @test Pathogen._shift_events(ShiftTestRNG(0.75), exposed, extents, wide_obs) === exposed
end

@testset "Common shift preserves replay and retained parent scores" begin
  rng = MersenneTwister(811)
  for T in (SEIR, SEI, SIR, SI)
    exposed = State_E in T
    removed = State_R in T
    n = 5
    states = [State_I, removed ? State_R : State_S, State_S, State_S, State_S]
    initial = removed ? -Inf : NaN
    pop = Population(DataFrame(x=rand(rng, n)), 0.2 .+ rand(rng, n, n))
    spark(p, pop, i) = 0.25 + i / 10
    unit(p, pop, i) = 1.0
    pair(p, pop, i, j) = pop.distances[j, i]
    functions = (spark, unit, pair, unit)
    rf = RiskFunctions{T}(functions..., (unit for _ in 1:(exposed + removed))...)
    rp = RiskParameters{T}((Float64[] for _ in 1:(4 + exposed + removed))...)
    network = TransmissionNetwork(states)
    Pathogen.update!(network, EndogenousTransmission(3, 1))
    Pathogen.update!(network, EndogenousTransmission(4, 3))
    prior = TNDistribution(0.1 .+ rand(rng, n), 0.1 .+ rand(rng, n, n))
    extents = T == SEIR ? EventExtents{T}((0.25, 2.0), 1.0, 1.0) :
              T == SEI ? EventExtents{T}((0.25, 2.0), 1.0) :
              T == SIR ? EventExtents{T}(1.0, 1.0) : EventExtents{T}(1.0)

    for _ in 1:10
      dates = cumsum(0.5 .+ rand(rng, 6))
      infection = [-Inf, initial, dates[2], dates[4], NaN]
      exposure = [-Inf, initial, dates[1], dates[3], NaN]
      removal = [dates[5], initial, dates[6], NaN, NaN]
      infection_obs = infection .+ (0.25 .+ 0.25 .* rand(rng, n))
      removal_obs = removal .+ (0.25 .+ 0.25 .* rand(rng, n))
      events = Events{T}((exposed ? (exposure,) : ())..., infection,
                         (removed ? (removal,) : ())...)
      obs = EventObservations{T}(infection_obs, (removed ? (removal_obs,) : ())...)
      original = convert(Vector{Float64}, events)
      shifted = Pathogen._shift_events(rng, events, extents, obs)
      @test shifted !== events
      @test isequal(convert(Vector{Float64}, events), original)
      translated = convert(Vector{Float64}, shifted)
      finite = isfinite.(original)
      offsets = translated[finite] - original[finite]
      @test all(x -> isapprox(x, first(offsets); atol=1e-14), offsets)
      @test isequal(translated[.!finite], original[.!finite])

      ll, rates, tx = Pathogen.loglikelihood(rp, rf, events, pop, states)
      shifted_ll, shifted_rates, shifted_tx = Pathogen.loglikelihood(rp, rf, shifted, pop, states)
      @test isfinite(ll) && shifted_ll ≈ ll
      @test shifted_tx == tx
      @test shifted_rates.external == rates.external
      @test shifted_rates.internal == rates.internal
      for weights in (nothing, prior)
        score = Pathogen._network_logprobabilities(network, rates, weights, tx, states)
        shifted_score = Pathogen._network_logprobabilities(network, shifted_rates, weights,
                                                          shifted_tx, states)
        @test all(isfinite, score)
        @test shifted_score == score
      end
    end
  end
end
