module SyntheticContacts

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, StableRNGs, Statistics, Random
using DataFrames, Distributions

# Both fictional rosters match the published totals. Their episode sizes,
# contact attributes and the pairing between attributes and outcomes are invented.
function roster(positive_in_group_a; seed=171)
  sizes = [fill(2, 127); fill(3, 7)]
  households = reduce(vcat, [fill(i, sizes[i]) for i in eachindex(sizes)])
  recorded = falses(length(households))
  recorded[1:2:37] .= true              # 19 episodes with one secondary case
  recorded[end-2:end] .= true           # one episode with three
  rng = StableRNG(seed)
  a = falses(length(households))
  positives = shuffle(rng, findall(recorded))
  negatives = shuffle(rng, findall(.!recorded))
  a[positives[1:positive_in_group_a]] .= true
  a[negatives[1:(138-positive_in_group_a)]] .= true
  @assert sum(a) == 138 && sum(recorded) == 22
  @assert length(unique(households[recorded])) == 20
  return DataFrame(episode=households, a=a, recorded=recorded)
end

# During one invented observation interval a record appears at rate λ.
# A unit exponential prior on λ makes 1-exp(-λ) uniform on (0,1).
function exact(data)
  function probability(group)
    hits = count(group .& data.recorded)
    return Beta(1 + hits, 1 + count(group) - hits)
  end
  return (a=probability(data.a), b=probability(.!data.a))
end

function build(data; chains=4, seed=742)
  reporting = DiseaseProcess(:eligible, :recorded)
  reporting[:eligible, :recorded] = RateFormula(:a) * data.a + RateFormula(:b) * (.!data.a)
  roster = Population(select(data, :episode, :a))
  model = ILM(roster, reporting; initial=fill(:eligible, nrow(data)), window=(0, 1))
  visits = VisitSchedule([(i, 1.0) for i in 1:nrow(data)]; positive_states=[:recorded])
  cases = findall(data.recorded)
  fixed_paths = Dict(i => Event[] for i in findall(.!data.recorded))
  fit = MCMC(model, visits, data.recorded; fixed_paths, parameters=(a=0.1, b=0.1),
             priors=(a=Gamma(1,1), b=Gamma(1,1)))
  rng = StableRNG(seed)
  for c in 1:chains
    events = [Event(i, i, :eligible => :recorded, 1 - rand(rng)) for i in cases]
    start!(rng, fit; history=History(model, events),
           parameters=(a=0.02+rand(rng)/4, b=0.02+rand(rng)/4))
  end
  return fit
end

# The endpoint is exact and everyone can have at most one record.
# Only its time and the two rates are uncertain here.
moves() = (ShiftEventTime(0.4), RateGibbs(:a, :b))

function sample(data; warmup=250, draws=1000, kwargs...)
  starts = build(data; kwargs...)
  fit = StudyTools.analyse(starts, (ParameterValue(:a), ParameterValue(:b));
      planning=StableRNG(743), production=StableRNG(744), chains=length(starts.markov_chains),
      warmup, sweeps=draws)
  rates = history_draws(fit, 1)
  return DataFrame(chain=rates.chain, sweep=rates.sweep,
                   a=-expm1.(-rates.a), b=-expm1.(-rates.b))
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  using Statistics
  for n in (17, 5)
    data = SyntheticContacts.roster(n)
    exact = SyntheticContacts.exact(data)
    draws = SyntheticContacts.sample(data)
    println((exact=(mean(exact.a), mean(exact.b)), sampled=(mean(draws.a), mean(draws.b))))
  end
end
