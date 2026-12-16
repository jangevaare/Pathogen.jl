# Shared fixtures use the risk functions loaded on every worker by runtests.jl.
function rng_fixture(::Type{S}, phylo) where S <: DiseaseStateSequence
  n = 5
  pop = Population(DataFrame(riskfactor1=ones(n)), ones(n, n))
  funcs = Any[_zero, _constant, _powerlaw, _one]
  params = [Float64[], [1.0], [2.0, 1.0], Float64[]]
  priors = [UnivariateDistribution[], UnivariateDistribution[Uniform(0.5, 1.5)],
            UnivariateDistribution[Uniform(1.0, 3.0), Uniform(0.5, 1.5)], UnivariateDistribution[]]
  for state in (State_E, State_R)
    if state ∈ S
      push!(funcs, _constant)
      push!(params, [0.5])
      push!(priors, UnivariateDistribution[Uniform(0.3, 0.7)])
    end
  end
  rf = RiskFunctions{S}(funcs...)
  rp = RiskParameters{S}(params...)
  states = [State_I; fill(State_S, n-1)]
  sim = phylo ? Simulation(pop, states, rf, rp, JC69(0.05)) : Simulation(pop, states, rf, rp)
  extents = S == SEIR ? EventExtents{S}(30.0, 0.2, 0.2) :
            S == SEI ? EventExtents{S}(30.0, 0.2) :
            S == SIR ? EventExtents{S}(0.2, 0.2) : EventExtents{S}(0.2)
  return sim, RiskPriors{S}(priors...), extents, states
end

function rng_observe(rng, sim::Simulation{S}) where S
  if State_R ∈ S
    observe(rng, sim, Uniform(0.0, 0.1), Uniform(0.0, 0.1); seq_len=16, force=true)
  else
    observe(rng, sim, Uniform(0.0, 0.1); seq_len=16)
  end
end

function rng_mcmc(obs, sim, priors, extents, states)
  if sim.substitution_model === nothing
    MCMC(obs, extents, sim.population, states, sim.risk_functions, priors)
  else
    MCMC(obs, extents, sim.population, states, sim.risk_functions, priors,
         JC69abs, UnivariateDistribution[Uniform(0.01, 0.1)])
  end
end

function rng_snapshot(mc)
  (mc.iterations, [convert(Array{Float64, 2}, e) for e in mc.events],
   [convert(Vector{Float64}, rp) for rp in mc.risk_parameters],
   [(tn.external, tn.internal) for tn in mc.transmission_network],
   mc.substitution_model === nothing ? nothing :
     [Tuple(getproperty(sm, f) for f in propertynames(sm)) for sm in mc.substitution_model],
   mc.log_posterior)
end
