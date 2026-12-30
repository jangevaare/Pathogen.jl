# Use non-overlapping batch means on the original clock. For a date or
# source, linearize sum(I*x)/sum(I) as I*(x-mean)/mean(I), so gaps in
# occurrence do not become spurious consecutive observed cases.
function _batch_errors(x,batches)
  n, chains = size(x)
  # Subtract a common calendar offset before scaling. For a range
  # spanning zero, subtracting an endpoint could overflow instead.
  lower, upper = Inf, -Inf
  for y in x
    ismissing(y) && continue
    lower, upper = min(lower,y), max(upper,y)
  end
  lower > upper && return (mean=missing,occurrence=0.0,mcse=missing,
                           occurrence_mcse=missing,flat=true,sparse=true)
  origin = clamp(0.0,lower,upper)
  scale = max(upper-origin,origin-lower)
  iszero(scale) && (scale = 1.0)
  total, used = 0.0, 0
  flat = false
  for c in 1:chains
    first_value = missing
    changed = false
    for i in 1:n
      y = x[i,c]
      ismissing(y) && continue
      ismissing(first_value) && (first_value = y)
      changed |= y != first_value
      used += 1
      total += (y-origin)/scale
    end
    # An absent episode is not a second distinct observation of its date.
    flat |= !changed
  end
  center = total/used
  frequency = used/length(x)
  variation, presence = 0.0, 0.0
  between, between_presence = 0.0, 0.0
  sparse = false
  for c in 1:chains
    chain_sum, chain_hits, occupied = 0.0, 0, 0
    for b in 1:batches
      lo, hi = div((b-1)*n,batches)+1, div(b*n,batches)
      len = hi-lo+1
      residual, hits = 0.0, 0
      for i in lo:hi
        y = x[i,c]
        ismissing(y) && continue
        residual += (y-origin)/scale-center
        hits += 1
      end
      occupied += hits > 0
      variation += (residual/frequency)^2/len
      presence += (hits-len*frequency)^2/len
      chain_sum += residual
      chain_hits += hits
    end
    sparse |= occupied < 2
    between += (chain_sum/frequency/n)^2
    between_presence += (chain_hits/n-frequency)^2
  end
  v = variation/(chains*batches-1)/length(x)
  f = presence/(chains*batches-1)/length(x)
  if chains > 1
    v = max(v,between/(chains*(chains-1)))
    f = max(f,between_presence/(chains*(chains-1)))
  end
  # Equal batch means can occur by chance, particularly for rare
  # indicators. Treat differences at roundoff in the scaled range as
  # unresolved too. Only known constants can win with zero pilot loss.
  error = sqrt(v)*scale
  mcse = sparse || (!flat && (sqrt(v) <= 8eps(Float64) || iszero(error))) ? missing : error
  hit_error = used < length(x) && sqrt(f) <= 8eps(Float64) ? missing : sqrt(f)
  estimate = clamp(muladd(center,scale,origin),lower,upper)
  return (mean=estimate,occurrence=frequency,mcse=mcse,
          occurrence_mcse=hit_error,flat=flat,sparse=sparse)
end

function _question_scale(fit::MCMC,q)
  problem = fit.problem
  q isa InfectionDate && return problem.model.window[2]-problem.model.window[1]
  if q isa ParameterValue
    prior = getproperty(problem.priors,q.parameter)
    s = try
      std(prior)
    catch err
      err isa MethodError || rethrow()
      NaN
    end
    return 0 < s < Inf ? s : max(1.0,abs(getproperty(problem.parameters,q.parameter)))
  end
  return 1.0
end

function _acquisition_bounds(p::InferenceProblem,i,ordinal)
  g = p.model.graph
  # A transition ordinal only identifies an acquisition ordinal when
  # that transition is the unique way an episode can begin.
  count(t -> t.acquisition,g.transitions) == 1 || return nothing
  for w in p.constraints.windows
    w.individual == i && w.occurrence == ordinal && _is_acquisition(g,w.transition) &&
      return (w.lower,w.upper)
  end
  return nothing
end

function _fixed_dates(p,q)
  a = _acquisition_bounds(p,q.person,q.episode)
  a === nothing && return false
  q isa InfectionDate && return a[1] == a[2]
  b = _acquisition_bounds(p,q.other,q.other_episode)
  # The question is strictly earlier. A tie counts as false.
  return b !== nothing && (a[2] < b[1] || a[1] >= b[2])
end

# A perfect positive test in an episode state forces at least one
# acquisition since entry if the person started outside any episode.
# A path may include several acquisitions before the same positive.
function _acquisition_required(problem, i, episode, time=nothing)
  m = problem.model
  g = m.graph
  any(w -> w.individual == i && w.occurrence >= episode &&
           (time === nothing || w.upper <= time) &&
           _is_acquisition(g,w.transition),problem.constraints.windows) && return true
  episode == 1 && !(m.initial[i] in g.episode_states) || return false
  for (law, data) in _observations(problem.law, problem.data)
    law isa VisitSchedule && law.specificity isa Real && law.specificity == 1 &&
      issubset(law.positive_states, g.episode_states) || continue
    for (k, (person, visit)) in enumerate(law.visits)
      person == i && (time === nothing || visit <= time) && data[k] === true && return true
    end
  end
  return false
end

# Dates and attributions condition on an acquisition. A one-pass
# analysis fixes the cases. In a graph fit we need evidence that each
# required episode is present, independently of this pilot's draws.
function _known_denominator(problem::InferenceProblem, q)
  q isa CustomQuestion && return q.always_defined
  q isa Union{TransmissionRoute,ReproductionNumber} && return false
  q isa Union{InfectionDate,Before,InfectedBy} || return true
  problem.model.conditioning === :first_event && return true
  fixed(i,n) = !(i in problem.hidden) || _acquisition_required(problem,i,n)
  return fixed(q.person,q.episode) && (!(q isa Before) || fixed(q.other,q.other_episode))
end

_pilot_reference(fit) = isempty(fit.markov_chains) ? nothing : first(fit.markov_chains).current.history

function _pilot_episode_present(fit::MCMC,reference,i,episode)
  p = fit.problem
  episode == 0 && return p.model.initial[i] in p.model.graph.episode_states
  if reference !== nothing && (p.model.conditioning === :first_event || !(i in p.hidden))
    return _acquired_event(reference,i,episode) !== nothing
  end
  return _acquisition_required(p,i,episode)
end

function _pilot_cohort_present(fit::MCMC,q)
  p = fit.problem
  from,to,_ = _cohort_question_limits(fit,q)
  from_entry = from === nothing || from <= p.model.window[1]
  fixed_count = p.model.conditioning === :first_event && from_entry && to == p.model.window[2]
  reference = _pilot_reference(fit)
  if reference !== nothing
    for e in acquisitions(reference)
      if (fixed_count || !(e.individual in p.hidden)) &&
         (from === nothing || from < e.time) && e.time <= to
        return true
      end
    end
  end
  for w in p.constraints.windows
    _is_acquisition(p.model.graph,w.transition) &&
      (from === nothing || from < w.lower) && w.upper <= to && return true
  end
  return from_entry && any(i -> _acquisition_required(p,i,1,to),eachindex(p.model.initial))
end

function _known_denominator(fit::MCMC,q)
  if q isa TransmissionRoute
    # Date proposals can retime these episodes. Consult a start only
    # when the path or its acquisitions are fixed by the fit.
    reference = _pilot_reference(fit)
    return all(r -> _pilot_episode_present(fit,reference,r...),q.route)
  elseif q isa ReproductionNumber
    return _pilot_cohort_present(fit,q)
  end
  return _known_denominator(fit.problem,q)
end

# A truly integrated one-person answer can be constant by construction.
# Do not reward a sampled indicator merely for staying on one side.
function _known_constant(problem::InferenceProblem,q,method)
  q isa ParameterValue && return _point_prior(problem.priors[q.parameter])
  (q isa CustomQuestion || _multi_source_question(q)) && return false
  q isa Union{InfectionDate,Before} && _fixed_dates(problem,q) && return true
  if q isa _StatusQuestion && _si_status_roster(problem)
    limits = _acquisition_bounds(problem,q.person,1)
    # No window means either infectious at entry or known to stay
    # susceptible throughout follow-up. Both give a constant answer.
    (limits === nothing || q.time === nothing || q.time < first(limits) ||
     q.time >= last(limits) || (method === :conditional && q.time == first(limits))) && return true
  end
  q isa EverInfected && _acquisition_required(problem,q.person,1,q.time) && return true
  if q isa InfectedBy
    return method === :conditional && isempty(problem.hidden) && isempty(problem.priors) &&
           !(problem.model isa EpidemicModel{PhyloILM})
  end
  if q isa Union{EverInfected,InfectiousAt} && method === :conditional
    return _fixed_status(problem,q.person)
  end
  return !(q.person in problem.hidden) && (!(q isa Before) || !(q.other in problem.hidden))
end

function _known_constant(fit::MCMC{M},q,method) where M
  # With just one uncertain link, summing over that link removes the last
  # source of randomness. More than one link can couple the answer to
  # other parents through the genealogy, even on entirely fixed paths.
  if q isa InfectedBy && method === :conditional && M === PhyloILM &&
     isempty(fit.problem.hidden) && isempty(fit.problem.priors)
    reference = _pilot_reference(fit)
    return reference !== nothing && count(_ -> true, acquisitions(reference)) == 1
  end
  if _multi_source_question(q) && method === :conditional
    return M !== PhyloILM && isempty(fit.problem.hidden) && isempty(fit.problem.priors)
  end
  return _known_constant(fit.problem,q,method)
end

# A large pooled error alone can still win if every candidate has trouble
# moving between two regions. Check whether individual chains give mutually
# incompatible answers or occurrence rates. Use the same batch estimator
# as for the pooled comparison, including the gaps between episodes.
function _pilot_chain_conflict(values,batches)
  size(values,2) > 1 || return false
  reports = [_batch_errors(view(values,:,column:column),batches) for column in axes(values,2)]
  for i in eachindex(reports), j in 1:i-1
    left, right = reports[i], reports[j]
    if _pilot_apart(left.mean,left.mcse,right.mean,right.mcse) ||
       _pilot_apart(left.occurrence,left.occurrence_mcse,right.occurrence,right.occurrence_mcse)
      return true
    end
  end
  return false
end

# Even when two estimates share a chain, the sum of their standard
# errors bounds the standard error of their difference. Allow for rounding
# when checking quantities that are known exactly.
function _pilot_apart(left,left_error,right,right_error)
  any(ismissing,(left,left_error,right,right_error)) && return false
  tolerance = max(3 * (left_error + right_error), 8eps(max(abs(left),abs(right))))
  return abs(left-right) > tolerance
end

function _pilot_error(fit,q,method,values,batches,seconds,scale=_question_scale(fit,q))
  v = _batch_errors(values,batches)
  if v.occurrence == 1 && !_known_denominator(fit,q)
    v = merge(v, (occurrence_mcse=missing,))
  end
  flag = if ismissing(v.mean)
    :absent
  elseif v.sparse || ismissing(v.mcse) || ismissing(v.occurrence_mcse)
    :insufficient
  elseif _pilot_chain_conflict(values,batches)
    :conflict
  elseif v.flat
    iszero(v.mcse) && _known_constant(fit,q,method) ? :fixed : :flat
  else
    :varying
  end
  err = flag === :varying ? max(v.mcse/scale,v.occurrence_mcse) :
        flag === :fixed ? v.occurrence_mcse : Inf
  return (method=method,v=v,flag=flag,error=err,seconds=seconds)
end
