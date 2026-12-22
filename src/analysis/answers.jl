function _acquired_event(h, i, episode)
  k = 0
  for e in acquisitions(h,i)
    k += 1
    k == episode && return e
  end
  return nothing
end

function _sampled_parent(d,e)
  child = EpisodeID(e.individual,e.id)
  for link in d.sources
    if link.child === child
      return link.source === nothing ? 0 : link.source.individual
    end
  end
  throw(ArgumentError("No recorded source for this acquisition"))
end

function _conditional_parents(fit,d,q)
  h = d.history
  _acquired_event(h,q.person,q.episode) === nothing && return nothing
  p = d.parameters
  m = _draw_model(fit, h)
  request = (person=q.person,episode=q.episode,ordinals=zeros(Int,length(h.initial)))
  result = Dict{Int,Float64}()
  supported = _each_source(m,h,p,request) do child,logs
    if m isa EpidemicModel{PhyloILM}
      logs = _genetic_source_logs(m,h,p,d.sources,child,logs)
    end
    for (origin,logprob) in logs
      j = origin === nothing ? 0 : origin.individual
      result[j] = get(result,j,0.0) + exp(logprob)
    end
    return true
  end
  supported || throw(ArgumentError("No supported source for this acquisition"))
  return result
end

const _MULTI_SOURCE_QUESTIONS = (:introductions,:route,:reproduction)
_multi_source_question(q) = q.kind in _MULTI_SOURCE_QUESTIONS

function _route_links(h,q)
  route,introduced = q.detail
  episodes = EpisodeID[]
  for (i,n) in route
    if n == 0
      h.initial[i] in h.graph.episode_states || return nothing
      push!(episodes,EpisodeID(i,0))
    else
      e = _acquired_event(h,i,n)
      e === nothing && return nothing
      push!(episodes,EpisodeID(i,e.id))
    end
  end
  incoming = Dict{EpisodeID,_Source}(episodes[j] => episodes[j-1] for j in 2:length(episodes))
  introduced && (incoming[first(episodes)] = nothing)
  return incoming
end

function _route_answer(fit,d,q,method)
  h = d.history
  incoming = _route_links(h,q)
  incoming === nothing && return missing
  if method === :draw
    n = count(link -> haskey(incoming,link.child) && incoming[link.child] === link.source,d.sources)
    return Float64(n == length(incoming))
  end
  # Without genetic evidence, source assignments factor by child within
  # this history. The route is the intersection of its required links.
  m = _draw_model(fit, h)
  ids = Set(child.id for child in keys(incoming))
  logprobability = 0.0
  supported = _each_source(m,h,d.parameters;ids=ids) do child,logs
    expected = incoming[child]
    slot = findfirst(row -> first(row) === expected,logs)
    logprobability += slot === nothing ? -Inf : last(logs[slot])
    return true
  end
  supported || throw(ArgumentError("No supported source for an acquisition"))
  return exp(logprobability)
end

function _cohort_question_limits(fit,q)
  from,to,cutoff = q.detail
  stop = cutoff === nothing ? _summary_end(fit) : cutoff
  upper = to === nothing ? stop : to
  upper <= stop && (from === nothing || from < upper) ||
    throw(ArgumentError("Use an increasing cohort interval ending on or before the cutoff"))
  return from,upper,stop
end

function _offspring_answer(fit,d,q,method)
  h = d.history
  from,to,cutoff = _cohort_question_limits(fit,q)
  if method === :draw
    lower = from === nothing ? first(h.window) : from
    upper = min(to,last(h.window))
    lower < upper || return missing
    count = first(_offspring(h,d.sources,[lower,upper],min(cutoff,last(h.window)),h.inferred_window))
    return count.episodes == 0 ? missing : count.offspring/count.episodes
  end
  cohort = Set{EpisodeID}()
  children = Set{Int}()
  for e in acquisitions(h)
    e.time > cutoff && break
    push!(children,e.id)
    if (from === nothing || from < e.time) && e.time <= to
      push!(cohort,EpisodeID(e.individual,e.id))
    end
  end
  isempty(cohort) && return missing
  return _conditional_source_count(fit,d,h,cohort;ids=children)/length(cohort)
end

function _conditional_source_count(fit,d,h,origins;ids=nothing)
  m = _draw_model(fit, h)
  total = 0.0
  supported = _each_source(m,h,d.parameters;ids=ids) do _,logs
    for (source,logprobability) in logs
      source in origins && (total += exp(logprobability))
    end
    return true
  end
  supported || throw(ArgumentError("No supported source for an acquisition"))
  return total
end

function _multi_source_answer(fit,d,q,method)
  q.kind === :route && return _route_answer(fit,d,q,method)
  q.kind === :reproduction && return _offspring_answer(fit,d,q,method)
  method === :draw && return Float64(count(link -> link.source === nothing,d.sources))
  return _conditional_source_count(fit,d,d.history,(nothing,))
end

function _sampled_answer(fit,d,q)
  if q.kind === :callback
    result = q.detail.f(d)
    ismissing(result) && return missing
    result isa Real && isfinite(Float64(result)) ||
      throw(ArgumentError("Return a finite real or missing from $(q.detail.label)"))
    return Float64(result)
  end
  if q.kind === :parameter
    j = findfirst(==(q.parameter),_draw_names(fit,d.parameters))
    return _draw_values(fit,d.parameters)[j]
  end
  if q.kind in (:infectious,:ever,:episodes)
    t = q.time === nothing ? _summary_end(fit) : q.time
    info = _person_draw(_stored_history(d),q.person,t)
    q.kind === :episodes && return Float64(info.episodes)
    return Float64(q.kind === :ever ? info.acquired : info.infectious)
  end
  h = d.history
  e = _acquired_event(h,q.person,q.episode)
  e === nothing && return missing
  q.kind === :date && return e.time
  q.kind === :source && return Float64(_sampled_parent(d,e) == q.other)
  other = _acquired_event(h,q.other,q.other_episode)
  other === nothing && return missing
  return Float64(e.time < other.time)
end

function _check_question(fit::MCMC{S,M}, q; parameters=nothing) where {S,M}
  q.kind === :callback && return
  if q.kind === :parameter
    if S === DiseaseGraph || parameters !== nothing
      names = _draw_names(fit,parameters)
    else
      if isempty(fit.markov_chains)
        names = Symbol.(_parameters(fit.risk_priors))
        if fit.substitution_model !== nothing && isconcretetype(fit.substitution_model)
          append!(names,fieldnames(fit.substitution_model))
        end
      else
        names = _draw_names(fit,first(fit.markov_chains).current.parameters)
      end
    end
    q.parameter in names || throw(ArgumentError("No estimated parameter named $(q.parameter)"))
    return
  end
  needs_sources = q.kind === :source || q.kind in _MULTI_SOURCE_QUESTIONS
  if q.kind === :route
    route,_ = q.detail
    for (i,n) in route
      checkbounds(_roster(fit),i)
      S !== DiseaseGraph && n > 1 &&
        throw(ArgumentError("One-pass fits have at most one follow-up episode per person"))
    end
  elseif q.kind === :reproduction
    from,to,cutoff = _cohort_question_limits(fit,q)
    if S === DiseaseGraph
      for t in (from,to,cutoff)
        t === nothing || _check_time(fit.problem.model,t,:right)
      end
    end
  elseif q.kind !== :introductions
    checkbounds(_roster(fit),q.person)
    q.other > 0 && checkbounds(_roster(fit),q.other)
  end
  if S === DiseaseGraph
    q.time === nothing || _check_time(fit.problem.model,q.time,:right)
    needs_sources && _require_sources(fit.problem.model)
  elseif q.episode != 1 || q.other_episode != 1
    throw(ArgumentError("One-pass fits have at most one follow-up episode per person"))
  end
  if needs_sources && q.estimator === :draw && M === ILM
    throw(ArgumentError("Use conditional source probabilities or sample_sources for an ILM"))
  end
end

function _estimator(fit::MCMC{S,M}, q, prefer_draw=false; parameters=nothing) where {S,M}
  _check_question(fit,q;parameters=parameters)
  if q.kind in _MULTI_SOURCE_QUESTIONS
    if q.estimator === :conditional && M === PhyloILM
      throw(ArgumentError("Sequence evidence couples source assignments. Use retained links for this question"))
    end
    q.estimator === :auto || return q.estimator
    return M === ILM ? :conditional : :draw
  end
  allowed = q.kind === :source ||
            (q.kind in (:ever,:infectious) && _conditional_status_support(fit,q.person))
  if q.estimator === :conditional && !allowed
    if S === DiseaseGraph && q.kind in (:ever,:infectious)
      throw(ArgumentError(_conditional_status_issue(fit.problem,q.person)))
    end
    throw(ArgumentError("No conditional estimator for this question"))
  end
  q.estimator === :auto || return q.estimator
  if prefer_draw && !(q.kind === :source && M === ILM)
    return :draw
  end
  return allowed ? :conditional : :draw
end

# One filter answers both status questions at a given time. Likewise,
# conditioning on one acquisition gives the probabilities of all its
# possible parents, including the expensive genetic corrections.
function _question_groups(fit,questions,methods,skip=nothing)
  index = Dict{Tuple,Int}()
  groups = Vector{Int}[]
  for j in eachindex(questions)
    skip === nothing || methods[j] !== skip[j] || continue
    q = questions[j]
    if methods[j] === :draw || _multi_source_question(q)
      push!(groups,[j])
      continue
    end
    key = q.kind === :source ? (:source,q.person,q.episode) :
          (:status,q.person,q.time === nothing ? _summary_end(fit) : q.time)
    slot = get!(index,key,length(groups)+1)
    slot > length(groups) && push!(groups,Int[])
    push!(groups[slot],j)
  end
  return groups
end

function _answer_group!(out,fit,d,questions,methods,group)
  j = first(group)
  q = questions[j]
  if _multi_source_question(q)
    out[j] = _multi_source_answer(fit,d,q,methods[j])
  elseif methods[j] === :draw
    out[j] = _sampled_answer(fit,d,q)
  elseif q.kind === :source
    probabilities = _conditional_parents(fit,d,q)
    for k in group
      out[k] = probabilities === nothing ? missing : get(probabilities,questions[k].other,0.0)
    end
  else
    t = q.time === nothing ? _summary_end(fit) : q.time
    status = _conditional_status(fit.problem,d,q.person,t)
    for k in group
      out[k] = questions[k].kind === :ever ? status.ever : status.infectious
    end
  end
end

# Keep answers only within this traversal. Reuse a conditional answer
# across draws only when all its conditioning inputs are fixed by the fit.
function _answer_reader(fit,questions,methods; skip=nothing)
  groups = _question_groups(fit,questions,methods,skip)
  fixed = map(groups) do group
    # A positive visit can settle whether infection ever occurred while
    # the chance of still being infectious depends on the recovery rate.
    all(j -> !_multi_source_question(questions[j]) && methods[j] === :conditional &&
             _known_constant(fit.problem,questions[j],methods[j]), group)
  end
  out = fill!(Vector{Union{Missing,Float64}}(undef,length(questions)),missing)
  first_draw = true
  return function (draw,cost=nothing)
    for (i,group) in enumerate(groups)
      fixed[i] && !first_draw && continue
      start = cost === nothing ? zero(UInt64) : time_ns()
      _answer_group!(out,fit,draw,questions,methods,group)
      cost === nothing || (cost[first(group)] += time_ns()-start)
    end
    first_draw = false
    return out
  end
end

function _question_frame(questions,estimators,chain,sweep,index,values)
  labels = map(_question_label,questions)
  return DataFrame(chain=chain,sweep=sweep,index=index,question=labels[index],
                   estimator=estimators[index],value=values)
end

# Record numeric answers on the worker. Neither the worker specification
# nor the returned columns need the fit's previous draws.
struct _QuestionRecorder{F}
  model::F
  questions::Vector{InferenceQuestion}
  estimators::Vector{Symbol}
  every::Int
end

function _run_recorded!(run,stream,mc,show,channel,record::_QuestionRecorder)
  sweeps, values = Int[], Union{Missing,Float64}[]
  answers = _answer_reader(record.model,record.questions,record.estimators)
  function monitor(draw)
    # The transition is complete. _advance! installs it after this call.
    t = mc.iterations+1
    t % record.every == 0 || return
    push!(sweeps,t)
    append!(values,answers(draw))
  end
  run(stream,mc,show,channel,monitor)
  return mc,(sweeps=sweeps,values=values)
end

function _stream_questions!(rng,fit,n,plan,every,save_every,kwargs)
  n > 0 && every > 0 || throw(ArgumentError("Use a positive sweep count and recording interval"))
  k = length(plan.questions)
  k > 0 || throw(ArgumentError("Select at least one question"))
  model = _empty_fit(fit)
  record = _QuestionRecorder(model,plan.questions,plan.estimators,Int(every))
  start = rng === nothing ? (fit,) : (rng,fit)
  chunks = iterate!(start...,n,plan;save_every=save_every,_recorder=record,kwargs...)
  chain, sweep, index = Int[], Int[], Int[]
  values = Union{Missing,Float64}[]
  for (c,chunk) in enumerate(chunks)
    append!(values,chunk.values)
    for t in chunk.sweeps, j in 1:k
      push!(chain,c)
      push!(sweep,t)
      push!(index,j)
    end
  end
  return _question_frame(plan.questions,plan.estimators,chain,sweep,index,values)
end

"""
    question_draws!([rng,] fit, n, plan; every=1, save_every=0, kwargs...)

Advance the chains by `n` sweeps and return numeric answers in the same
format as [`question_draws`](@ref). Record on absolute sweep numbers
divisible by `every`. The table covers this call only. Run warmup first.
Each successful call updates the restart state. If evaluating a question
fails, the fit keeps its earlier checkpoint. A caller-supplied random
stream or a callback with side effects may already have advanced.
By default no new histories are saved. Set `save_every` to a positive interval to also keep complete
draws for new questions, cluster summaries or retrospective attribution.
Pass the same plan and settings when resuming. For one serial chain,
keep any explicitly supplied RNG and reuse its advancing state. Without
one, the chain resumes its own checkpointed stream. Other keywords go to
[`iterate!`](@ref).
For long runs, process the returned table in chunks.
"""
question_draws!(rng::AbstractRNG,fit::MCMC,n::Integer,plan;every::Integer=1,
                save_every::Integer=0,kwargs...) =
  _stream_questions!(rng,fit,n,plan,every,save_every,kwargs)
question_draws!(fit::MCMC,n::Integer,plan;every::Integer=1,save_every::Integer=0,kwargs...) =
  _stream_questions!(nothing,fit,n,plan,every,save_every,kwargs)
