using Test, Pathogen, Random, StableRNGs
import AbstractMCMC, MCMCDiagnosticTools, SliceSampling, LogDensityProblems
isdefined(@__MODULE__, :_powerlaw) || include("risk_functions.jl")
isdefined(@__MODULE__, :rng_fixture) || include("rng_fixtures.jl")

function optional_fit(phylo, n)
  sim, priors, ee, states = rng_fixture(SIR, phylo)
  simulate!(MersenneTwister(42), sim; tmax=50.0)
  obs = rng_observe(MersenneTwister(13), sim)
  fit = rng_mcmc(obs, sim, priors, ee, states)
  start!(MersenneTwister(53), fit, n; attempts=30, progress=false)
  @assert length(fit.markov_chains) == n
  return fit
end

@testset "AbstractMCMC advances and resumes actual Pathogen sweeps" for phylo in (false, true)
  fit = optional_fit(phylo, 4)
  expected = deepcopy(fit)
  sampler = EpidemicSampler(risk_parameters=TransformedMH(),
    event_times=BatchedEventMoves(0.08; batch_size=2),
    substitution_parameters=phylo ? SliceUpdate() : AdaptiveMH())
  calls = Tuple{Int,Int,Int,Bool}[]
  function record(rng, m, settings, draw, state, i; kwargs...)
    @test rng !== state.chain.chain_rng
    rand(rng) # A callback that subsamples saves cannot perturb a trajectory.
    @test m === state.work.model && kwargs[:chain_number] == draw.chain
    @test draw.statistics.iteration == draw.sweep
    push!(calls, (draw.chain, draw.sweep, i, draw.warmup))
  end
  a, b = StableRNG(59), StableRNG(59)
  out = sample_epidemic(a, fit, sampler, 15; warmup=5, keep_warmup=true, adapt_cov=3,
                        progress=false, callback=record)
  @test out isa AbstractMCMC.SamplingOutput
  @test size(out) == (20,4)
  @test out.iterations == 1:20
  @test length(calls) == 80
  @test all(((c, j, j, j <= 5) in calls) for c in 1:4 for j in 1:20)
  @test all(mc -> mc.iterations == 0, fit.markov_chains)
  @test all(j -> out[1,j].chain == j && out[1,j].warmup && !out[6,j].warmup, 1:4)
  @test all(j -> out.sampler_states[j].work.scratch !== out.sampler_states[1].work.scratch, 2:4)
  @test all(j -> out.sampler_states[j].work.model.population.risks !==
                 out.sampler_states[1].work.model.population.risks, 2:4)
  @test all(s -> Pathogen.OnlineStats.nobs(s.chain.Σrp) == 5, out.sampler_states)
  @test all(s -> s.chain.iterations == 20, out.sampler_states)
  @test all(s -> !ismissing(s), out.sampling_stats)
  if Threads.nthreads() > 1
    threaded = sample_epidemic(StableRNG(59), fit, sampler, 15; warmup=5,
        keep_warmup=true, adapt_cov=3, progress=false, ensemble=AbstractMCMC.MCMCThreads())
    @test isequal([rng_snapshot(s.chain) for s in out.sampler_states],
                  [rng_snapshot(s.chain) for s in threaded.sampler_states])
  end
  final_state = out.sampler_states[1]
  params = convert(Vector{Float64}, out[end,1].risk_parameters)
  phylo && append!(params, Pathogen._sm_vector(out[end,1].substitution_model))
  @test AbstractMCMC.getparams(final_state) == params
  @test AbstractMCMC.getstats(final_state).log_posterior == out[end,1].log_posterior
  payload = AbstractMCMC.ParamsWithStats(final_state.work.model, sampler, out[end,1],
                                         final_state; stats=true)
  @test collect(values(payload.params)) == params
  @test payload.stats.changed_times == out[end,1].statistics.changed_times

  iterate!(b, expected, 20, sampler; adapt_cov=3, adapt_until=5, progress=false)
  @test rand(a) == rand(b)
  @test isequal(rng_snapshot.(expected.markov_chains),
                [rng_snapshot(s.chain) for s in out.sampler_states])
  opts = (parents=((1,2),), event_ids=(2,), graph=true, custom=(twice=d -> 2d.risk_parameters[1],))
  named = diagnostic_draws(out; opts...)
  legacy = diagnostic_draws(expected; burnin=5, opts...)
  @test named.names == legacy.names
  @test named.chains == collect(1:4)
  @test named.sweeps == fill(6:20, 4)
  @test isequal(named.values, legacy.values)
  @test diagnostic_draws(out; include_warmup=true).sweeps == fill(1:20, 4)
  @test diagnostic_draws(out[:, [4,2]]).chains == [4,2]
  @test diagnostics(out; opts...).quantity == named.names
  @test diagnostic_trace(out; quantities=(:mean_infection_time,)).warmup == 5
  @test sampler_statistics(out).proposals == sampler_statistics(expected; burnin=5).proposals
  @test all(==(15), sampler_statistics(out).sweeps)
  @test_throws ArgumentError sample_epidemic(out[1:10, :], 4; progress=false)
  @test_throws ArgumentError sample_epidemic(out[:,[1,1]], 4; progress=false)

  before = [rng_snapshot(s.chain) for s in out.sampler_states]
  subset = sample_epidemic(out[:,[4,2]], 2; callback=record, progress=false)
  @test [subset[1,j].chain for j in 1:2] == [4,2]
  more = sample_epidemic(out, 7; progress=false)
  iterate!(b, expected, 7, sampler; adapt_cov=3, adapt_until=5, progress=false)
  @test size(more) == (7,4)
  @test more.iterations == 21:27
  @test all(d -> !d.warmup, more.samples)
  @test all(s -> s.chain.iterations == 20, out.sampler_states)
  @test isequal([rng_snapshot(s.chain) for s in out.sampler_states], before)
  @test all(s -> Pathogen.OnlineStats.nobs(s.chain.Σrp) == 5, more.sampler_states)
  @test diagnostic_draws(more).sweeps == fill(21:27, 4)
  @test isequal(rng_snapshot.(expected.markov_chains),
                [rng_snapshot(s.chain) for s in more.sampler_states])
end

@testset "Uneven starts retain per-chain sweep labels" begin
  fit = optional_fit(false, 2)
  sampler = EpidemicSampler(event_times=SIRTimeGibbs())
  iterate!(StableRNG(8), fit.markov_chains[1], fit, 2, sampler; progress=false)
  out = sample_epidemic(StableRNG(34), fit, sampler, 5; warmup=3, keep_warmup=true, progress=false)
  @test diagnostic_draws(out).sweeps == [6:10,4:8]
  @test_throws ArgumentError diagnostic_trace(out)
  @test diagnostic_trace(out; warmup=0).warmup == 0
end

@testset "Discarded warmup still updates the tuner" begin
  fit = optional_fit(false, 1)
  sampler = EpidemicSampler(event_times=SIRTimeGibbs())
  saved = Int[]
  record(rng, m, settings, draw, state, i; kwargs...) = push!(saved, draw.sweep)
  output = sample_epidemic(StableRNG(1), fit, sampler, 8; warmup=4, callback=record, progress=false)
  @test saved == 5:12
  @test size(output) == (8,1)
  @test output.iterations == 5:12
  @test Pathogen.OnlineStats.nobs(only(output.sampler_states).chain.Σrp) == 4
  @test output[1,1].statistics.events.likelihood_calls == 1
  @test_throws ArgumentError diagnostic_draws(output; burnin=12)
  @test_throws ArgumentError sample_epidemic(StableRNG(11), fit, sampler, 7; warmup=-1)
  rng = StableRNG(21)
  @test_throws ArgumentError sample_epidemic(rng, fit, sampler, 0; progress=false)
  @test rand(rng) == rand(StableRNG(21))
end
