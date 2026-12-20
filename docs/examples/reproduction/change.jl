module ChangingContacts

using Pathogen, StableRNGs

function outbreak(; seed=55117, n=480, seeds=8)
  people = Population(DataFrame(id=1:n))
  initial = [i <= seeds ? :I : :S for i in 1:n]
  # Eligible recipients have equal weights. With everyone else susceptible
  # one infectious person contributes a total of 0.42 per day to start.
  recipient(p, pop, i, states, k) = (k == 1 ? 0.42 : 0.16) / (n-1)
  pressure = SourceRates(0.0002, FactorizedRates(recipient, 1.0))
  model = EpidemicModel(TNILM, DiseaseGraph(SIR), people, initial,
                        (0, 45), (infection=pressure, removal=0.2); changes=[15.0])
  simulation = simulate!(StableRNG(seed), Simulation(model))
  # In this teaching example all entry infections occurred at day zero.
  return simulation, zeros(seeds)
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
