"""
    OutbreakRealization

One saved outbreak chosen for illustration. `key` identifies a chain and
sweep or a particle and ancestor. `weight` is its original posterior weight.
`probability` is the mass of the requested selection stratum before
balancing examples. `basis` distinguishes all draws, presence of an
answer, saved outcomes and links sampled conditional on the history.
Both probabilities also have log-scale versions. Use `links` for
every view of this outbreak. They can be retained, augmented or unavailable.
For an ILM, augmentation leaves `state.transmissions` empty.
"""
struct OutbreakRealization{K,S,L,G}
  key::K
  weight::Float64
  logweight::Float64
  state::S
  links::L
  genealogy::G
  provenance::Symbol
  stratum::Symbol
  basis::Symbol
  probability::Float64
  log_probability::Float64
  answer::Union{Missing,Float64}
end

"""A collection of complete outbreaks chosen by [`realizations`](@ref) for one result."""
struct RealizationSet{R} <: AbstractVector{OutbreakRealization}
  result::R
  examples::Vector{OutbreakRealization}
end
Base.IndexStyle(::Type{<:RealizationSet}) = IndexLinear()
Base.size(examples::RealizationSet) = size(examples.examples)
Base.getindex(examples::RealizationSet,i::Int) = examples.examples[i]

_draw_key(fit,row) = (chain=row.chain, sweep=row.sweep)
_draw_key(fit::ParticleFit,row) = (particle=row.particle, ancestor=row.ancestor)

function _selection_stratum(value,q)
  value === true && (value = :yes)
  value === false && (value = :no)
  value in (:all,:defined,:undefined) && return value
  value in (:yes,:no) && _question_outcome(q) === :binary && return value
  throw(ArgumentError("Use :all, :defined or :undefined. A binary question also accepts true or false."))
end

# Required parents are person numbers for single-source questions and exact
# episode identities for routes. An impossible order is a defined, false route.
function _parent_requirements(history,q::InfectedBy)
  event = _acquired_event(history,q.person,q.episode)
  isnothing(event) && return nothing
  return Dict(EpisodeID(q.person,event.id) => q.other)
end
_parent_requirements(history,q::TransmissionRoute) = _route_links(history,q)
_matches_parent(required::Int,actual) =
  isnothing(actual) ? iszero(required) : actual.individual == required
_matches_parent(required::_Source,actual) = required === actual

# For an ILM the parents are independent only after fixing this history and
# its parameters. Partition the complement of a route by its *first* failed
# link. This samples even very rare alternatives without a rejection loop.
function _route_options(fit,draw,q)
  required = _parent_requirements(draw.history,q)
  isnothing(required) && return nothing
  chosen = Dict{EpisodeID,Vector{_SourceLog}}()
  alternatives = Dict{EpisodeID,Vector{_SourceLog}}()
  children = EpisodeID[]
  first_failure = Float64[]
  log_match = 0.
  model = _draw_model(fit,draw.history)
  supported = _each_source(model,draw.history,draw.parameters;ids=Set(x.id for x in keys(required))) do child,logs
    matches = _SourceLog[]
    others = _SourceLog[]
    for pair in logs
      push!(_matches_parent(required[child],first(pair)) ? matches : others,pair)
    end
    push!(children,child)
    chosen[child], alternatives[child] = matches, others
    logmass(options) = foldl(_report_logadd,(last(x) for x in options);init=-Inf)
    push!(first_failure,log_match+logmass(others))
    log_match += logmass(matches)
    return true
  end
  supported || throw(ArgumentError("An acquisition does not have a supported source."))
  log_mismatch = foldl(_report_logadd,first_failure;init=-Inf)
  return (; children, chosen, alternatives, first_failure, log_match, log_mismatch)
end

# Zero-weight rows stay in the result so that every draw is identifiable.
# Remove them only from the sampling table. A uniform random value of zero
# must still select a possible history, even if the first row is impossible.
function _supported_choices(probabilities)
  indices = findall(>(0), probabilities)
  isempty(indices) && throw(ArgumentError("There are no outcomes with positive probability"))
  return (; indices, weights=Weights(probabilities[indices]))
end

_choose_supported(rng, table) = sample(rng, table.indices, table.weights)

function _conditional_links(rng,fit,draw,q,stratum)
  options = _route_options(fit,draw,q)
  # The posterior weight of each history already includes its probability
  # of belonging to the requested stratum.
  failure = if stratum === :yes
    length(options.children)+1
  else
    logs = options.first_failure
    _normalize_particles!(logs)
    _choose_supported(rng, _supported_choices(exp.(logs)))
  end
  fixed = Transmission[]
  for (position,child) in enumerate(options.children)
    position > failure && break
    choices = position == failure ? options.alternatives[child] : options.chosen[child]
    origin = first(_draw_origin(rng,_normalize_origins!(choices)))
    push!(fixed,Transmission(child,origin))
  end
  model = _draw_model(fit,draw.history)
  return first(_draw_sources(rng,model,draw.history,draw.parameters,fixed))
end

function _stratum_logprobability(source,result,row,stratum)
  stratum === :all && return 0.
  stratum === :defined && return row.defined ? 0. : -Inf
  stratum === :undefined && return row.defined ? -Inf : 0.
  row.defined || return -Inf
  fit, q = _analysis_fit(source), result.question
  draw = _draw_at(source,row)
  if isnothing(draw.sources) && q isa Union{InfectedBy,TransmissionRoute}
    options = _route_options(fit,draw,q)
    return stratum === :yes ? options.log_match : options.log_mismatch
  end
  # Integrated status probabilities can differ from the stored person's
  # path. Only the realized path can be shown as an example of that answer.
  actual = result.estimator === :draw ? row.value : _sampled_answer(fit,draw,q)
  return actual == (stratum === :yes) ? 0. : -Inf
end

function _stratum_weights(source,result,stratum)
  stratum === :all && return (table=_supported_choices(result.draws.weight),logmass=0.)
  prior = source isa ParticleFit ? source.logweights : result.draws.logweight
  logs = copy(prior)
  adjustment = zeros(length(logs))
  for (i,row) in enumerate(eachrow(result.draws))
    isfinite(logs[i]) || continue
    adjustment[i] = _stratum_logprobability(source,result,row,stratum)
    adjustment[i] == -Inf && (logs[i] = -Inf)
  end
  any(isfinite,logs) || throw(ArgumentError(
    "No supported saved history for the $stratum selection. Retain more histories or choose another group."))
  logmass = _condition_weights!(logs,prior,adjustment)
  return (table=_supported_choices(exp.(logs)),logmass=logmass)
end

function _example_links(rng,fit,draw,q,stratum)
  !isnothing(draw.sources) && return draw.sources, :retained
  model = _draw_model(fit,draw.history)
  _decomposed(model) || return nothing, :unavailable
  if stratum in (:yes,:no) && q isa Union{InfectedBy,TransmissionRoute}
    return _conditional_links(rng,fit,draw,q,stratum), :augmented
  end
  return sample_sources(rng,model,draw.history,draw.parameters), :augmented
end

function _example(rng,source,result,index,stratum,logmass)
  row = result.draws[index,:]
  draw = _snapshot(_draw_at(source,row))
  fit, q = _analysis_fit(source), result.question
  links, provenance = _example_links(rng,fit,draw,q,stratum)
  forest = fit.model isa EpidemicModel{PhyloILM} ? genealogy(fit,draw) : nothing
  # Only an explicitly requested source question may read the augmentation.
  # A user's callback should see the same fitted state it saw in posterior.
  answer = if q isa _SourceQuestion
    linked = (history=draw.history,parameters=draw.parameters,sources=links)
    _sampled_answer(fit,linked,q)
  elseif result.estimator === :draw
    row.value
  else
    _sampled_answer(fit,draw,q)
  end
  basis = stratum === :all ? :all :
          stratum in (:defined,:undefined) ? :defined_answer :
          provenance === :augmented && q isa Union{InfectedBy,TransmissionRoute} ?
          :conditional_links : :saved_outcomes
  return OutbreakRealization(_draw_key(source,row),row.weight,row.logweight,draw.state,
                             links,forest,provenance,stratum,basis,exp(logmass),logmass,answer)
end

function _same_selection(source::ParticleFit,selection,rows)
  weights, logs = _particle_weights(source)
  return rows.particle == eachindex(weights) && rows.ancestor == source.ancestors &&
         rows.logweight == logs && rows.weight == weights
end

function _same_selection(source,selection,rows)
  chains = _analysis_fit(source).markov_chains
  selection.iterations == [mc.iterations for mc in chains] || return false
  return _same_chain_rows(chains,selection,rows.chain,rows.sweep,rows.weight,rows.logweight)
end

# Resolve the DataFrame columns once. Each comparison checks every saved
# key and weight, including when a plot combines several source results.
function _same_chain_rows(chains,selection,ids,sweeps,weights,logweights)
  n = length(ids)
  weight, logweight = inv(n), -log(n)
  index = 0
  for (c,mc) in enumerate(chains)
    for j in (1+selection.burnin):selection.thin:length(mc.draws)
      index += 1
      index <= n && ids[index] == c && sweeps[index] == mc.saved_sweeps[j] &&
        weights[index] == weight && logweights[index] == logweight || return false
    end
  end
  return index == n
end

# Continuing a fit can change its sample without changing its identity.
# A table can still describe the old answer. Views that fetch histories
# from the fit must check their keys and weights before using them.
function _check_result(source,result)
  result.fit === source && result.selection.analysis_id == _analysis_fit(source).problem.analysis_id ||
    throw(ArgumentError("Use the fit that produced this answer."))
  _same_selection(source,result.selection,result.draws) ||
    throw(ArgumentError("The posterior sample has changed. Recalculate posterior before selecting histories."))
end

"""
    realizations(rng, result; n=6, given=:all, strata=nothing)

Choose `n` complete outbreaks with replacement, using the selected posterior
weights. Set `given=:defined` to require the episode or cohort, or
`given=:undefined` to show its absence. For binary questions use
`given=true`, `given=false`, or e.g. `strata=(true,false,:undefined)` for
a deliberately balanced display. Selection cycles through the specified
groups. Panel counts cannot be used as probability estimates.

Each example retains its dates, parameters and all transmission links
together. A source-decomposed ILM receives one compatible set of links
per example. For a retained network or a status question, stratum masses
come from realized matches, which may differ from a conditional estimate.
A group with no supported history raises an error.
"""
function realizations(rng::AbstractRNG,source,result::PosteriorResult;
                      n::Integer=6,given=:all,strata=nothing)
  _check_result(source,result)
  n > 0 || throw(ArgumentError("Choose a positive number of examples"))
  !isnothing(strata) && given !== :all &&
    throw(ArgumentError("Choose one group with given or several groups with strata"))
  requests = isnothing(strata) ? (given,) : strata
  requests isa Union{Tuple,AbstractVector} && 0 < length(requests) <= n ||
    throw(ArgumentError("Choose at least one example per requested group"))
  groups = map(value -> _selection_stratum(value,result.question),requests)
  allunique(groups) || throw(ArgumentError("Specify each selection group once"))
  choices = map(group -> _stratum_weights(source,result,group),groups)
  examples = OutbreakRealization[]
  for i in 1:n
    group = mod1(i,length(groups))
    choice = choices[group]
    index = _choose_supported(rng, choice.table)
    push!(examples,_example(rng,source,result,index,groups[group],choice.logmass))
  end
  return RealizationSet(result,examples)
end

"""
    posterior_predictive(rng, result; n=1, outbreak=:new, law=nothing)

Generate fresh measurements using weighted posterior parameter draws. For
`:new`, repeat the outbreak with the fitted entry states, window, risk model
and observation law. Neither the observed records nor the fixed paths are
imposed on the replicate. For `:same`, retain each selected history and
repeat only its measurements. Supply `law` to change the measurement design.
Each replicate identifies its posterior draw, epidemic state and observations.
"""
function posterior_predictive(rng::AbstractRNG,source,result::PosteriorResult;
                              n::Integer=1,outbreak=:new,law=nothing)
  _check_result(source,result)
  n > 0 || throw(ArgumentError("Choose a positive number of replicates"))
  outbreak in (:new,:same) || throw(ArgumentError("Choose :new or :same for outbreak"))
  fit = _analysis_fit(source)
  model = fit.model
  if outbreak === :new && model.conditioning !== :fixed
    throw(ArgumentError("A new outbreak needs a fixed follow-up window. Use :same to repeat measurements."))
  end
  measurement = isnothing(law) ? model.observations : law
  isnothing(measurement) && throw(ArgumentError("Supply the observation law to replicate"))
  table = _supported_choices(result.draws.weight)
  return map(1:n) do _
    index = _choose_supported(rng, table)
    row = result.draws[index,:]
    draw = _snapshot(_draw_at(source,row))
    if outbreak === :same
      state = draw.state
      observations = observe(rng,fit,draw,measurement)
    else
      simulation = simulate!(rng,Simulation(model,_fit_parameters(fit.problem,draw)))
      state = simulation.state
      observations = observe(rng,simulation,measurement)
    end
    return (; key=_draw_key(source,row), outbreak, state, observations)
  end
end

realizations(rng::AbstractRNG,result::PosteriorResult;kwargs...) =
  realizations(rng,result.fit,result;kwargs...)

posterior_predictive(rng::AbstractRNG,result::PosteriorResult;kwargs...) =
  posterior_predictive(rng,result.fit,result;kwargs...)
