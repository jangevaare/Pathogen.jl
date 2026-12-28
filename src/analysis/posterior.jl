"""
    PosteriorResult

One scientific answer together with the records needed to interpret it.
`summary(result)` reports occurrence, the estimate given occurrence and,
for a binary question, their joint probability. The rows of `result.draws`
identify retained states. A conditional value in one row is an average
over alternatives, so use `result.distribution` for the spread of realized
outcomes. Treat the result and its source fit as read-only.
"""
struct PosteriorResult{Q,F,S,D,A}
  question::Q
  fit::F
  selection::S
  labels::Vector{String}
  window::Tuple{Float64,Float64}
  label::String
  conditioning::String
  outcome::Symbol
  units::String
  requested_estimator::Symbol
  estimator::Symbol
  fallback::Union{Nothing,String}
  draws::DataFrame
  distribution::D
  summary::A
end

Base.summary(result::PosteriorResult) = result.summary
function Base.show(io::IO, result::PosteriorResult)
  answer = summary(result)
  print(io, result.label, "\n  ", result.conditioning)
  # A particle can carry positive mass too small for an ordinary floating
  # point probability. The conditional answer still has a denominator.
  if iszero(answer.occurrence) && isfinite(answer.log_occurrence)
    print(io, " (log probability ", answer.log_occurrence, ")\n  ")
  else
    print(io, " (probability ", answer.occurrence, ")\n  ")
  end
  if ismissing(answer.estimate)
    print(io, answer.diagnostic)
  else
    print(io, "Estimate ", answer.estimate)
    isempty(result.units) || print(io, " ", result.units)
    if !ismissing(answer.joint_probability) && answer.occurrence < 1
      if iszero(answer.joint_probability) && answer.estimate > 0
        print(io, ", log joint probability ", answer.log_occurrence + log(answer.estimate))
      else
        print(io, ", joint probability ", answer.joint_probability)
      end
    end
    print(io, " (", result.estimator, " estimator)")
    isnothing(result.fallback) || print(io, "\n  ", result.fallback)
  end
end

_analysis_fit(fit::MCMC) = fit
_analysis_fit(fit::TemperedMCMC) = fit.cold
_analysis_fit(fit::ParticleFit) = fit.fit

function _population_labels(population)
  roster = population.risks
  column = hasproperty(roster,:name) ? roster.name :
           hasproperty(roster,:id) ? roster.id : 1:nrow(roster)
  labels = [ismissing(value) ? "person $i" : string(value) for (i,value) in enumerate(column)]
  # Even identical names refer to different members of the roster.
  return allunique(labels) ? labels : ["$label (row $i)" for (i,label) in enumerate(labels)]
end

function _posterior_rows(source::Union{MCMC,TemperedMCMC},q,burnin,thin)
  fit = _analysis_fit(source)
  any(chain -> length(chain.draws) <= burnin,fit.markov_chains) && throw(ArgumentError(
    "No retained histories in at least one chain. Use save_every=1 during inference or lower burnin."))
  rows = question_draws(fit,q;burnin,thin)
  clock = _answer_clock(fit,burnin,thin)
  stats = _answer_accumulator(clock)
  for (chain,value) in zip(rows.chain,rows.value)
    _accumulate_answer!(stats,clock,chain,value)
  end
  answer = _chain_summary(fit,q,first(rows.estimator),stats,clock)
  rows.weight = fill(inv(nrow(rows)),nrow(rows))
  rows.logweight = fill(-log(nrow(rows)),nrow(rows))
  method = source isa TemperedMCMC ? :cold : :chains
  return rows, answer, (; method,burnin,thin)
end

function _posterior_rows(source::ParticleFit,q,burnin,thin)
  burnin == 0 && thin == 1 ||
    throw(ArgumentError("Particles have weights and ancestry. Use all particles without burnin or thinning."))
  rows = question_draws(source,q)
  answer = _particle_summary(source,q,rows.value,rows.logweight)
  return rows, answer, (; method=:particles,burnin,thin)
end

function _draw_at(fit::MCMC,row)
  row.chain in eachindex(fit.markov_chains) || throw(ArgumentError("The selected chain is no longer available."))
  chain = fit.markov_chains[row.chain]
  index = searchsortedfirst(chain.saved_sweeps,row.sweep)
  index in eachindex(chain.draws) && chain.saved_sweeps[index] == row.sweep ||
    throw(ArgumentError("The selected history was discarded. Save complete histories with save_every=1."))
  return chain.draws[index]
end
_draw_at(source::TemperedMCMC,row) = _draw_at(source.cold,row)
function _draw_at(source::ParticleFit,row)
  index = row.particle
  index in eachindex(source.draws) && source.ancestors[index] == row.ancestor ||
    throw(ArgumentError("The selected particle and its lineage are no longer available."))
  return source.draws[index]
end

function _resolution(kind,values=Float64[],probabilities=Float64[])
  cdf = cumsum(probabilities)
  isempty(cdf) || (cdf[end] = 1.)
  return (; kind, values, probabilities, cdf)
end

# Conditional on a non-genetic history the origins are independent across
# acquisitions. Convolve the Bernoulli laws before mixing across histories.
# The coefficient at position k+1 is the probability of k introductions.
function _introduction_mass(fit,draw)
  mass = [1.]
  model = _draw_model(fit,draw.history)
  supported = _each_source(model,draw.history,draw.parameters) do _,logs
    external = findfirst(pair -> isnothing(first(pair)),logs)
    probability = isnothing(external) ? 0. : exp(last(logs[external]))
    push!(mass,0.)
    for j in length(mass):-1:2
      mass[j] = mass[j]*(1-probability) + mass[j-1]*probability
    end
    mass[1] *= 1-probability
    return true
  end
  supported || throw(ArgumentError("An acquisition does not have a supported source."))
  return mass
end

function _outcome_distribution(source,q,rows,answer,outcome,distribution)
  ismissing(answer.estimate) && return _resolution(:empty)
  distribution || return _resolution(:mean_only)
  if outcome === :binary
    probability = clamp(answer.estimate,0.,1.)
    return _resolution(:binary,[0.,1.],[1-probability,probability])
  end
  integrated = first(rows.estimator) === :conditional
  integrated && q isa ReproductionNumber && return _resolution(:mean_only)
  masses = Dict{Float64,Float64}()
  for row in eachrow(rows)
    row.defined || continue
    weight = exp(row.logweight-answer.log_occurrence)
    weight > 0 || continue
    if integrated && q isa IntroductionCount
      mass = _introduction_mass(_analysis_fit(source),_draw_at(source,row))
      for (j,probability) in enumerate(mass)
        masses[j-1] = get(masses,j-1,0.) + weight*probability
      end
    else
      masses[row.value] = get(masses,row.value,0.) + weight
    end
  end
  support = sort!(collect(keys(masses)))
  probabilities = [masses[x] for x in support]
  probabilities ./= sum(probabilities)
  return _resolution(outcome,support,probabilities)
end

function _interval(distribution,level,tail)
  if distribution.kind in (:empty,:mean_only,:binary)
    return (; level, lower=missing, median=missing, upper=missing)
  end
  # Use the inverse weighted empirical CDF. Interpolation could put the
  # endpoints between attainable counts or outside observed date support.
  quantile_at(p) = distribution.values[searchsortedfirst(distribution.cdf,p)]
  return (; level, lower=quantile_at(tail), median=quantile_at(0.5), upper=quantile_at(1-tail))
end

function _estimator_reason(fit,q,method)
  _requested_estimator(q) === :auto && method === :draw || return nothing
  if q isa _StatusQuestion
    return fit isa MCMC{DiseaseGraph} ? _conditional_status_issue(fit.problem,q.person) :
           "Conditional status requires fixed follow-up."
  end
  if q isa _MultipleSources
    return fit.model isa EpidemicModel{PhyloILM} ?
      "Sequence evidence couples the parents. Each draw retains their joint assignment." :
      "Each draw retains the transmission links for the whole outbreak."
  end
  return nothing
end

function _outcome_type(fit,q::ParameterValue)
  priors = fit.problem.priors
  if priors isa NamedTuple && haskey(priors,q.parameter) &&
     getproperty(priors,q.parameter) isa DiscreteUnivariateDistribution
    return :discrete
  end
  return _question_outcome(q)
end
_outcome_type(fit,q) = _question_outcome(q)

"""
    posterior(fit, question; burnin=1, thin=1, level=0.95, distribution=true)

Answer one question from saved states. Use the cold chains for a tempered
fit and all weighted particles for a particle fit. Chain selection counts
saved rows, with initialization normally dropped. The returned table keeps
the original sweep identifiers and any gaps in the answer.

For a binary outcome, `joint_probability` is the probability that the
question was defined **and** its answer was yes. For other outcomes,
intervals have equal tails conditional on a defined answer. Set
`distribution=false` for a mean alone, for example to skip the cost of
mixing introduction-count distributions. A conditional reproduction
estimate also has mean-only resolution. Use retained transmissions with
`ReproductionNumber(estimator=:draw)` for the spread of realized values.

Batch means estimate simulation error separately from outbreak uncertainty.
See [Flegal and Jones (2010)](https://doi.org/10.1214/09-AOS735).
"""
function posterior(source::Union{MCMC,TemperedMCMC,ParticleFit},q::InferenceQuestion;
                   burnin::Integer=source isa ParticleFit ? 0 : 1, thin::Integer=1,
                   level::Real=0.95, distribution::Bool=true)
  tail = _credible_tail(level)
  rows, stats, selection = _posterior_rows(source,q,burnin,thin)
  rows.defined = .!ismissing.(rows.value)
  fit = _analysis_fit(source)
  labels = _population_labels(fit.model.population)
  label, condition = _question_label(q,labels), _conditioning(q,labels)
  outcome, units = _outcome_type(fit,q), _question_units(q)
  requested, method = _requested_estimator(q), first(rows.estimator)
  fallback = _estimator_reason(fit,q,method)
  resolution = _outcome_distribution(source,q,rows,stats,outcome,distribution)
  answer = (; question=label, conditioning=condition, units, estimator=method,
            requested_estimator=requested, fallback, stats..., resolution=resolution.kind,
            _interval(resolution,level,tail)...)
  return PosteriorResult(q,source,selection,labels,fit.model.window,label,condition,
                         outcome,units,requested,method,fallback,rows,resolution,answer)
end
