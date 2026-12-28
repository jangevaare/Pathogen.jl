module ChangingContacts

using Pathogen, StableRNGs
using DataFrames, Distributions
import Pathogen: DiseaseGraph, simulate!

const contacts = (0.42, 0.16)
const recovery = 0.2
const change_day = 15

function outbreak(; seed=55117, n=480, seeds=8)
  people = Population(DataFrame(id=1:n))
  initial = [i <= seeds ? :I : :S for i in 1:n]
  # Eligible recipients have equal weights. With everyone else susceptible
  # one infectious person contributes a total of 0.42 per day to start.
  recipient(p, pop, i, states, k) = contacts[k] / (n-1)
  pressure = SourceRates(0.0002, FactorizedRates(recipient, 1.0))
  model = EpidemicModel(TNILM, DiseaseGraph(SIR), people, initial,
                        (0, 45), (infection=pressure, removal=recovery); changes=[change_day])
  simulation = simulate!(StableRNG(seed), Simulation(model))
  # In this teaching example all entry infections occurred at day zero.
  return simulation, zeros(seeds)
end

# For this SIR simulation, every new episode removes one susceptible.
# Keep susceptibility and the contact rate at their current values for
# one mean infectious lifetime. This comparison uses the known inputs.
function conditions(sim)
  initial = sim.history.initial
  n = length(initial)
  incidence = episode_incidence(sim, 0:45)
  new_cases = incidence.local_cases .+ incidence.imported
  susceptible = count(==(:S), initial) .- [0; cumsum(new_cases)]
  day = collect(0:45)
  contact_rate = [contacts[1 + (t >= change_day)] for t in day]
  potential = contact_rate .* susceptible ./ ((n-1) * recovery)
  return DataFrame(; day, susceptible, contact_rate, potential)
end

function instantaneous(sim, entry; days=7, generation_mean=5.0)
  estimate_Rt(sim, 0:45, Exponential(generation_mean); window=days,
              prehistory=entry, prior=Gamma(2.0, 0.5))
end

function daily_counts()
  local_cases = [0,18,25,22,21,15,12,9,7,5]
  imported = [10,1,2,0,1,0,0,0,0,0]
  return estimate_Rt(local_cases, [0.6,0.3,0.1]; imported, window=3,
                     prior=Gamma(4.0, 0.5))
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  using Pathogen
  sim, entry = ChangingContacts.outbreak()
  display(episode_incidence(sim, 0:45))
  display(ChangingContacts.instantaneous(sim, entry))
  display(cohort_reproduction(sim, 0:5:45))
  display(ChangingContacts.daily_counts())
end
