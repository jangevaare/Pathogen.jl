# Keep individual source episodes for a single child. A roster table
# reports people, so combine episodes of the same source as we visit them.
const _ParentEpisode = Union{Nothing,Tuple{Int,Int}}

function _source_method(source,recipient,episode,estimator)
  run = source isa PosteriorResult ? source.fit : source
  fit = _analysis_fit(run)
  if isnothing(estimator)
    if source isa PosteriorResult && source.question isa _SourceQuestion
      estimator = source.estimator
    elseif !isnothing(run.plan)
      planned = [method for (q,method) in zip(run.plan.questions,run.plan.estimators)
                 if q isa InfectedBy && q.episode == episode &&
                    (isnothing(recipient) || recipient == q.person)]
      allequal(planned) || throw(ArgumentError(
        "The plan used different estimators for these links. Pass a source result or choose one estimator."))
      isempty(planned) || (estimator = first(planned))
    end
  end
  q = InfectedBy(something(recipient,1),0;episode,estimator=something(estimator,:auto))
  return _estimator(fit,q)
end

function _add_source_masses!(totals::AbstractMatrix,i,logs,logweight)
  for (parent,logp) in logs
    j = isnothing(parent) ? 0 : parent.individual
    totals[j+1,i] = _report_logadd(totals[j+1,i],logweight+logp)
  end
end

function _add_source_masses!(totals::AbstractDict,i,logs,logweight,ordinal)
  for (parent,logp) in logs
    key = isnothing(parent) ? nothing : (parent.individual,ordinal(parent))
    totals[key] = _report_logadd(get(totals,key,-Inf),logweight+logp)
  end
end

# Unweighted draws can accumulate conditional probabilities directly.
# Keep very small contributions in log space, including those that
# would round to zero before the average is computed.
struct _MeanSources
  ordinary::Matrix{_RateSum}
  tiny::Matrix{Float64}
end

function _source_accumulator(run,model,method,recipient,n,draws)
  recipient === nothing || return Dict{_ParentEpisode,Float64}()
  joint = fill(-Inf,n+1,n)
  # A second table of compensated sums costs up to 16.1 MiB here.
  # Raw rates suffice only for equal draw weights and no extra
  # evidence or prior on the parent. Keep the log path otherwise.
  if run isa Union{MCMC,TemperedMCMC} && method === :conditional &&
     model.tnprior === nothing && !(model isa EpidemicModel{PhyloILM}) &&
     n <= 1024 && draws >= 8
    return _MeanSources(fill(_RateSum(),size(joint)),joint)
  end
  return joint
end

function _add_source_masses!(totals::_MeanSources,i,rates,logweight)
  scale,total = _rate_scale(rates)
  for (parent,rate) in rates
    j = isnothing(parent) ? 1 : parent.individual+1
    value = (rate/scale)/total
    if value >= floatmin(Float64)
      totals.ordinary[j,i] = _add_rate(totals.ordinary[j,i],value)
    else
      x = _rate_logprob(rate,scale,total)
      totals.tiny[j,i] = _report_logadd(totals.tiny[j,i],x)
    end
  end
end

_source_logs!(totals,count) = totals
function _source_logs!(totals::_MeanSources,count)
  joint = totals.tiny
  shift = log(count)
  for k in eachindex(joint)
    mass = _value(totals.ordinary[k])
    iszero(mass) && joint[k] == -Inf && continue
    p = mass/count
    logp = p >= floatmin(Float64) ? log(p) : log(mass) - shift
    joint[k] = _report_logadd(logp,joint[k]-shift)
  end
  return joint
end

# Each recipient conditions on a different subset of particles. In the
# recipient's own units even an episode with log probability -1e30 can
# have several plausible parents. Visit the largest weights first, so
# the first occurrence supplies a fixed origin for all subsequent sums.
function _source_order(run::ParticleFit,rows,n)
  logs = run.logweights
  weights = (; logs, peak=fill(-Inf,n), mass=fill(-Inf,n), occurrence=fill(-Inf,n))
  return view(rows,sortperm(logs;rev=true)),weights
end
_source_order(run,rows,n) = rows,nothing

_source_weight!(::Nothing,i,row) = row.logweight
function _source_weight!(weights,i,row)
  w = weights.logs[row.key.particle]
  weights.peak[i] == -Inf && (weights.peak[i] = w)
  centered = w-weights.peak[i]
  weights.mass[i] = _report_logadd(weights.mass[i],centered)
  weights.occurrence[i] = _report_logadd(weights.occurrence[i],row.logweight)
  return centered
end

function _collect_sources!(totals,used,particles,fit,rows,method,episode,recipient,
                           reader=_source_reader(fit,method;roster=isnothing(recipient)))
  weights = totals isa _MeanSources ? _source_rates : _source_logs
  for row in rows
    isfinite(row.logweight) || continue
    _episode_sources(fit,row.state,method,episode,recipient,reader,weights) do child,terms,ordinal
      i = child.individual
      used[i] += 1
      weight = _source_weight!(particles,i,row)
      # Roster tables group by person. Passing the unused ordinal
      # function can allocate a copy of the reader for every acquisition.
      if isnothing(recipient)
        _add_source_masses!(totals,i,terms,weight)
      else
        _add_source_masses!(totals,i,terms,weight,ordinal)
      end
    end
  end
end

function _source_totals(source,recipient,episode,estimator;selection...)
  result = source isa PosteriorResult
  run = result ? source.fit : source
  fit = _analysis_fit(run)
  inherited = result && source.question isa Union{InfectedBy,InfectionDate} ? source.question.episode : 1
  episode = something(episode,inherited)
  method = _source_method(source,recipient,episode,estimator)
  episode_override = result && episode != inherited
  estimator_override = result && source.question isa _SourceQuestion && method != source.estimator
  rows = selected_histories(source;selection...)
  n = length(fit.model.initial)
  people = isnothing(recipient) ? (1:n) : (recipient,)
  sums = _source_accumulator(run,fit.model,method,recipient,n,length(rows))
  used = zeros(Int,n)
  ordered,particles = _source_order(run,rows,n)
  _collect_sources!(sums,used,particles,fit,ordered,method,episode,recipient)
  totals = _source_logs!(sums,length(rows))
  return map(people) do i
    # For equal weights, preserve the same fraction as posterior_estimates.
    if particles === nothing
      occurrence = used[i]/length(rows)
      denominator = log_occurrence = log(occurrence)
    else
      log_occurrence = used[i] == length(rows) ? 0. : min(0.,particles.occurrence[i])
      occurrence = exp(log_occurrence)
      denominator = particles.mass[i]
    end
    answer = (; recipient=i,episode,estimator=method,episode_override,estimator_override,
                 occurrence,log_occurrence)
    masses = isnothing(recipient) ? view(totals,:,i) : totals
    return (; answer,denominator,masses)
  end
end

function _source_probability(logmass,denominator,log_occurrence)
  isfinite(denominator) || return (missing,-Inf)
  conditional = min(0.,logmass-denominator)
  joint = denominator == log_occurrence ? logmass : conditional+log_occurrence
  return exp(conditional),joint
end

"""
    source_probabilities(fit, person; episode=1, estimator=nothing, burnin=1, thin=1)
    source_probabilities(result; episode=nothing, estimator=nothing)

Report the chance of this acquisition and the probability of each parent
episode given the acquisition. The keys are `(person, episode_number)`,
with zero for an entry episode and `nothing` for outside. The corresponding
`joint_probabilities` include the chance of the acquisition. If it never
occurred, `probabilities` is missing. A source result supplies the recipient,
episode, selection and estimator. Overrides are flagged in the answer.
"""
function source_probabilities(source::Union{MCMC,TemperedMCMC,ParticleFit,PosteriorResult},
                              person::Integer;episode=nothing,estimator=nothing,selection...)
  answer,denominator,masses = only(_source_totals(source,person,episode,estimator;selection...))
  probabilities = isfinite(denominator) ? Dict{_ParentEpisode,Float64}() : missing
  log_joint_probabilities = Dict{_ParentEpisode,Float64}()
  for (parent,mass) in masses
    p,joint = _source_probability(mass,denominator,answer.log_occurrence)
    probabilities[parent] = p
    log_joint_probabilities[parent] = joint
  end
  joint_probabilities = Dict(parent => exp(value) for (parent,value) in log_joint_probabilities)
  return (; answer...,probabilities,joint_probabilities,log_joint_probabilities)
end

function source_probabilities(result::PosteriorResult;kwargs...)
  result.question isa Union{InfectedBy,InfectionDate} ||
    throw(ArgumentError("Supply the recipient number for this question."))
  return source_probabilities(result,result.question.person;kwargs...)
end

_person_masses(logs::AbstractVector,n) = logs
function _person_masses(logs::AbstractDict,n)
  joint = fill(-Inf,n+1)
  for (parent,logp) in logs
    j = isnothing(parent) ? 0 : first(parent)
    joint[j+1] = _report_logadd(joint[j+1],logp)
  end
  return joint
end

# A complete roster has n(n+1) rows. Allocate each column once, including
# the outside-source row, and leave impossible acquisitions undefined.
function _source_rows(totals,n)
  count = length(totals)*(n+1)
  recipient, episode, source = (Vector{Int}(undef,count) for _ in 1:3)
  estimator = Vector{Symbol}(undef,count)
  episode_override, estimator_override = (Vector{Bool}(undef,count) for _ in 1:2)
  probability = Vector{Union{Missing,Float64}}(undef,count)
  occurrence, log_occurrence, joint_probability, log_joint_probability =
    (Vector{Float64}(undef,count) for _ in 1:4)
  k = 0
  for (answer,denominator,masses) in totals
    logs = _person_masses(masses,n)
    for j in 0:n
      k += 1
      p,logp = _source_probability(logs[j+1],denominator,answer.log_occurrence)
      recipient[k], episode[k], source[k] = answer.recipient, answer.episode, j
      estimator[k] = answer.estimator
      episode_override[k], estimator_override[k] = answer.episode_override, answer.estimator_override
      probability[k] = p
      occurrence[k], log_occurrence[k] = answer.occurrence, answer.log_occurrence
      joint_probability[k], log_joint_probability[k] = exp(logp), logp
    end
  end
  return DataFrame((; recipient,episode,source,estimator,episode_override,estimator_override,
                    probability,occurrence,log_occurrence,joint_probability,log_joint_probability);
                   copycols=false)
end

"""
    transmission_probabilities(fit_or_result; episode=nothing, estimator=nothing)

Give one row per source and recipient, including source zero for an outside
introduction. `probability` conditions on the episode existing. Multiply by
`occurrence` to obtain the joint probability. A source result supplies its
episode and estimator. A fit defaults to episode one. Explicit changes are
flagged by `episode_override` and `estimator_override` on results.

Marginal answers cannot be assembled into one outbreak. Use
[`realizations`](@ref) for compatible whole networks.
"""
function transmission_probabilities(source;episode=nothing,estimator=nothing,selection...)
  totals = _source_totals(source,nothing,episode,estimator;selection...)
  return _source_rows(totals,length(totals))
end

"""
    source_ranking(result)
    source_ranking(results)

Rank possible parents of the requested acquisition by conditional probability.
A single `InfectedBy` result includes all sources. A collection compares only
the named sources, without rescaling their probabilities. All entries must
use the same sample, recipient, episode and estimator. `complete` tells whether
every possible source was requested, including outside.
"""
function source_ranking(result::PosteriorResult;episode=nothing,estimator=nothing,selection...)
  result.question isa InfectedBy || throw(ArgumentError("Supply an InfectedBy result."))
  totals = _source_totals(result,result.question.person,episode,estimator;selection...)
  table = _source_rows(totals,length(result.labels))
  filter!(row -> row.source != row.recipient,table)
  table.complete = trues(nrow(table))
  return sort!(table,:probability;rev=true)
end

function source_ranking(results::Union{Tuple,AbstractVector})
  isempty(results) && throw(ArgumentError("Supply at least one source result."))
  reference = first(results)
  all(r -> r isa PosteriorResult && r.question isa InfectedBy,results) ||
    throw(ArgumentError("Supply InfectedBy results."))
  q = reference.question
  for r in results
    _check_result(reference.fit,r)
    r.selection == reference.selection && r.question.person == q.person &&
      r.question.episode == q.episode && r.estimator == reference.estimator ||
      throw(ArgumentError("Compare one recipient, episode, sample and estimator."))
  end
  allunique(r.question.other for r in results) || throw(ArgumentError("Use each source once."))
  table = source_ranking(reference)
  named = Set(r.question.other for r in results)
  filter!(row -> row.source in named,table)
  table.complete .= length(named) == length(reference.labels)
  return table
end
