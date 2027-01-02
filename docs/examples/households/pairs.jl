module HouseholdPCR

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, CSV, LinearAlgebra, SparseArrays, StableRNGs, Statistics
using DataFrames, Distributions

pairs_table() = CSV.read(joinpath(@__DIR__, "uk_pcr_pairs.csv"), DataFrame)

# For two people we can integrate over both paths in four states.
# Bits in this label denote a positive PCR result, index case first.
function joint(beta)
  disease = DiseaseProcess(:NN, :PN, :NP, :PP)
  # With neither person positive, either can acquire the marker.
  disease[:NN, :PN] = 0.005
  disease[:NN, :NP] = 0.005
  # A positive partner adds beta to the other person's rate.
  disease[:NP, :PP] = 0.005 + beta
  disease[:PN, :PP] = 0.005 + beta
  # Each person clears the marker at the same rate.
  disease[:PN, :NN] = 0.20
  disease[:NP, :NN] = 0.20
  disease[:PP, :NP] = 0.20
  disease[:PP, :PN] = 0.20
  return disease
end

function probabilities(initial, days, beta)
  pop = Population(DataFrame(household=[1]))
  m = ILM(pop, joint(beta); initial=[initial], window=(0, days))
  fit = MCMC(m)
  start!(StableRNG(8), fit; history=History(m))
  return conditional_status(fit, 1; burnin=0).states
end

state(i, j) = ((:NN, :PN), (:NP, :PP))[j+1][i+1]

function log_likelihood(data, beta)
  total = 0.0
  for row in eachrow(data)
    initial = state(row.initial_index_pcr, row.initial_contact_pcr)
    final = state(row.final_index_pcr, row.final_contact_pcr)
    p = probabilities(initial, row.elapsed_days, beta)
    total += row.households * log(p[final])
  end
  return total
end

# Gauss–Laguerre quadrature approximates an integral with weight exp(-x)
# over x ≥ 0. If x has a unit exponential prior then beta = x * scale.
function posterior_mean(data, scale; nodes=48)
  k = collect(1.0:nodes)
  grid = eigen(SymTridiagonal(2k .- 1, k[1:end-1]))
  beta = scale .* grid.values
  likelihood = exp.([log_likelihood(data, b) for b in beta])
  weights = grid.vectors[1, :].^2 .* likelihood
  return dot(weights, beta) / sum(weights)
end

function compare()
  data = pairs_table()
  @assert sum(data.households) == 39
  ll = [log_likelihood(data, b) for b in (0.0, 0.02)]
  rates = [posterior_mean(data, s) for s in (0.02, 0.10)]
  @assert isapprox(ll, [-21.2729979455, -20.9718295748]; atol=1e-8)
  @assert isapprox(rates, [0.01921396114, 0.0467989885]; atol=1e-6)
  return (; ll, rates)
end

# The same model with one row per person. It also works when the joint
# state space is too large to write down. No cross-household edges exist.
function swabs()
  first_swab, second_swab, days = Bool[], Bool[], Int[]
  for r in eachrow(pairs_table()), h in 1:r.households
    append!(first_swab, (r.initial_index_pcr, r.initial_contact_pcr))
    append!(second_swab, (r.final_index_pcr, r.final_contact_pcr))
    append!(days, (r.elapsed_days, r.elapsed_days))
  end
  return (; first_swab, second_swab, days)
end

function individual_fit(results=swabs(); scale=0.02, seed=8, chains=4)
  (; first_swab, second_swab, days) = results
  n = length(days)
  pop = Population(DataFrame(household=repeat(1:(n÷2), inner=2)))
  partner = [isodd(i) ? i+1 : i-1 for i in 1:n]
  weights = sparse(partner, 1:n, ones(n))
  disease = DiseaseProcess(:negative, :positive; infectious=[:positive])
  disease[:negative, :positive] = Acquisition(SourceRates(0.005, RateFormula(:beta) * weights))
  disease[:positive, :negative] = 0.20
  initial = ifelse.(first_swab, :positive, :negative)
  m = TNILM(pop, disease; initial, window=(0, maximum(days)))
  tests = VisitSchedule(collect(enumerate(days)); positive_states=[:positive])
  fit = MCMC(m, tests, second_swab; parameters=(beta=scale,),
             priors=(beta=Gamma(1, scale),))

  # Construct one supported path per person, then vary its dates across
  # chains. The start uses only the paired observations.
  rng = StableRNG(seed)
  for chain in 1:chains
    final = ifelse.(second_swab, :positive, :negative)
    events = [Event(i, i, initial[i] => final[i], days[i]*rand(rng))
              for i in 1:n if initial[i] != final[i]]
    history = History(m, events)
    start!(rng, fit; history, parameters=(beta=rand(rng, Exponential(scale)),))
  end
  return fit
end

# One random-person path attempt per move. Holding the parents fixed
# during the rate update separates within-pair and background counts.
moves() = (fill(ConditionalPath(), 8)..., RateGibbs(:beta; condition_on_network=true))

function sample_paths(; person=2, warmup=250, draws=1000, kwargs...)
  results = swabs()
  stop = results.days[person]
  starts = individual_fit(results; kwargs...)
  questions = (ParameterValue(:beta), InfectiousAt(person, stop))
  fit = StudyTools.analyse(starts, questions; planning=StableRNG(9), production=StableRNG(10),
                           chains=length(starts.markov_chains), warmup, sweeps=draws)
  # The common process window extends one day beyond the second
  # swab for some pairs. Summarize this person at their own swab.
  return history_draws(fit, person; time=stop)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  println(HouseholdPCR.compare())
end
