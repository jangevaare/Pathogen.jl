"""
    PosteriorResult

One scientific answer together with the records needed to interpret it.
`summary(result)` reports occurrence, the estimate given occurrence and,
for a binary question, their joint probability. `log_joint_probability`
preserves the mass of positive answers even when particle weights underflow.
The rows of `result.draws`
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
    if iszero(answer.estimate) && !ismissing(answer.log_joint_probability) &&
       isfinite(answer.log_joint_probability)
      print(io, "Log probability given occurrence ", answer.log_joint_probability - answer.log_occurrence)
    else
      print(io, "Estimate ", answer.estimate)
    end
    isempty(result.units) || print(io, " ", result.units)
    if !ismissing(answer.joint_probability) && answer.occurrence < 1
      if iszero(answer.joint_probability) && isfinite(answer.log_joint_probability)
        print(io, ", log joint probability ", answer.log_joint_probability)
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

# Keep one copy of the selection for a batch. Every answer uses the same
# keys and weights, even when the set of histories with an answer differs.
function _posterior_sample(source::Union{MCMC,TemperedMCMC},questions,methods,burnin,thin)
  fit = _analysis_fit(source)
  retained = _retained(fit,burnin,thin)
  reader = _answer_reader(fit,questions,methods)
  n = _retained_count(fit,burnin,thin)
  values = [Vector{Union{Missing,Float64}}(undef,n) for _ in questions]
  chain, sweep = Vector{Int}(undef,n), Vector{Int}(undef,n)
  clock = _answer_clock(fit,burnin,thin)
  stats = [_answer_accumulator(clock) for _ in questions]
  _each_answer(retained,reader) do i,c,s,answers
    chain[i], sweep[i] = c, s
    for (j,value) in enumerate(answers)
      values[j][i] = value
      _accumulate_answer!(stats[j],clock,c,value)
    end
  end
  keys = (; chain, sweep, weight=fill(inv(n),n), logweight=fill(-log(n),n))
  method = source isa TemperedMCMC ? :cold : :chains
  selection = (; method,burnin,thin,analysis_id=fit.problem.analysis_id,
               iterations=[mc.iterations for mc in fit.markov_chains])
  summaries = [_chain_summary(fit,q,m,a,clock) for (q,m,a) in zip(questions,methods,stats)]
  return (; keys,selection,values,summaries)
end

function _posterior_sample(source::ParticleFit,questions,methods,burnin,thin)
  burnin == 0 && thin == 1 ||
    throw(ArgumentError("Particles have weights and ancestry. Use all particles without burnin or thinning."))
  weight, logweight = _particle_weights(source)
  keys = (; particle=collect(eachindex(weight)),ancestor=copy(source.ancestors),weight,logweight)
  selection = (; method=:particles,burnin,thin,analysis_id=source.fit.problem.analysis_id)
  values = eachrow(_particle_question_values(source,questions,methods))
  conditional = [similar(logweight) for _ in questions]
  summaries = [_particle_summary(source,q,v,logweight,w) for (q,v,w) in zip(questions,values,conditional)]
  return (; keys,selection,values,summaries,conditional)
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

# With independent origins, each child increases the count by zero or
# one. After each update, position k+1 holds the probability of k children.
# Work backwards to avoid counting one child twice. Sequence evidence
# can couple parents, in which case we use their retained joint assignment.
function _count_mass!(mass,fit,reader,draw,q)
  definition = _count_definition(fit,draw.history,q)
  push!(empty!(mass),1.)
  _each_child_probability(reader,draw,definition) do probability
    iszero(probability) && return
    push!(mass,0.)
    for j in length(mass):-1:2
      mass[j] = mass[j]*(1-probability) + mass[j-1]*probability
    end
    mass[1] *= 1-probability
  end
  return definition.denominator
end

function _sample_masses!(masses,values,weights)
  for (value,weight) in zip(values,weights)
    ismissing(value) && continue
    weight > 0 || continue
    masses[value] = get(masses,value,0.) + weight
  end
end

_count_draws(source::ParticleFit,selection) = source.draws
_count_draws(source,selection) =
  (d for (_,_,d) in _retained(_analysis_fit(source),selection.burnin,selection.thin))

function _mix_counts!(masses,fit,q,draws,defined,weights)
  reader = _source_reader(fit;roster=true)
  mass = Float64[]
  for (draw,available,weight) in zip(draws,defined,weights)
    available && weight > 0 || continue
    denominator = _count_mass!(mass,fit,reader,draw,q)
    for (j,probability) in enumerate(mass)
      iszero(probability) && continue
      value = (j-1)/denominator
      masses[value] = get(masses,value,0.) + weight*probability
    end
  end
end

function _outcome_distribution(source,q,rows,answer,outcome,distribution,selection)
  ismissing(answer.estimate) && return _resolution(:empty)
  distribution || return _resolution(:mean_only)
  if outcome === :binary
    probability = clamp(answer.estimate,0.,1.)
    return _resolution(:binary,[0.,1.],[1-probability,probability])
  end
  integrated = first(rows.estimator) === :conditional
  masses = Dict{Float64,Float64}()
  if integrated && q isa Union{IntroductionCount,ReproductionNumber}
    draws = _count_draws(source,selection)
    _mix_counts!(masses,_analysis_fit(source),q,draws,rows.defined,rows.conditional_weight)
  else
    _sample_masses!(masses,rows.value,rows.conditional_weight)
  end
  support = sort!(collect(keys(masses)))
  probabilities = [masses[x] for x in support]
  probabilities ./= sum(probabilities)
  # A particle's contribution can underflow when it enters the mixture
  # or during normalization. Exclude outcomes with no remaining mass.
  if any(iszero,probabilities)
    keep = findall(!iszero,probabilities)
    return _resolution(outcome,support[keep],probabilities[keep])
  end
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
    return _conditional_status_issue(fit.problem,q.person)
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
    posterior(fit, questions; ...)

Answer one question from saved states or supply a collection or sampling
plan to get a vector of results in order. Requests from a saved plan keep
the selected estimator. Supply an explicit estimator for a comparison.
Use [`posterior_estimates`](@ref) to stream chain summaries without storing
per-question tables. Use the cold chains for a tempered
fit and all weighted particles for a particle fit. Chain selection counts
saved rows, with initialization normally dropped. Each result keeps
the original sweep identifiers and any gaps in the answer. Its `weight`
column covers the whole sample. The `conditional_weight` column sums to
one over histories where the answer is defined, or zero if none qualify.
Recalculate after continuing a fit before requesting linked views.

For a binary outcome, `joint_probability` is the probability that the
question was defined **and** its answer was yes. For other outcomes,
intervals have equal tails conditional on a defined answer. Set
`distribution=false` for a mean alone, for example to skip the cost of
mixing introduction-count distributions. For realized reproduction, count
children through the cutoff and divide by cohort size within each history.
Conditional estimates combine independent source probabilities before
averaging these distributions. Genetic fits use the retained joint links.

Batch means estimate simulation error separately from outbreak uncertainty.
See [Flegal and Jones (2010)](https://doi.org/10.1214/09-AOS735).
"""
function posterior(source::Union{MCMC,TemperedMCMC,ParticleFit},request;
                   burnin::Integer=source isa ParticleFit ? 0 : 1, thin::Integer=1,
                   level::Real=0.95, distribution::Bool=true)
  tail = _credible_tail(level)
  questions,methods = _question_spec(source,request)
  sample = _posterior_sample(source,questions,methods,burnin,thin)
  labels = _population_labels(_analysis_fit(source).model.population)
  results = map(eachindex(questions)) do j
    q, method, stats = questions[j], methods[j], sample.summaries[j]
    value = sample.values[j] isa Vector ? sample.values[j] : collect(sample.values[j])
    n = length(value)
    rows = DataFrame((; sample.keys...,index=fill(j,n),question=fill(_question_label(q),n),
                       estimator=fill(method,n),value);copycols=false)
    rows.defined = .!ismissing.(value)
    rows.conditional_logweight = if source isa ParticleFit
      sample.conditional[j]
    else
      [ok ? w-stats.log_occurrence : -Inf for (ok,w) in zip(rows.defined,rows.logweight)]
    end
    rows.conditional_weight = exp.(rows.conditional_logweight)
    _posterior_result(source,labels,q,method,sample.selection,rows,stats,distribution,level,tail)
  end
  return request isa InferenceQuestion ? only(results) : results
end

function _posterior_result(source,labels,q,method,selection,rows,stats,distribution,level,tail)
  fit = _analysis_fit(source)
  label, condition = _question_label(q,labels), _conditioning(q,labels)
  outcome, units = _outcome_type(fit,q), _question_units(q)
  requested = _requested_estimator(q)
  fallback = _estimator_reason(fit,q,method)
  resolution = _outcome_distribution(source,q,rows,stats,outcome,distribution,selection)
  answer = (; question=label, conditioning=condition, units, estimator=method,
            requested_estimator=requested, fallback, stats..., resolution=resolution.kind,
            _interval(resolution,level,tail)...)
  return PosteriorResult(q,source,selection,labels,fit.model.window,label,condition,
                         outcome,units,requested,method,fallback,rows,resolution,answer)
end
