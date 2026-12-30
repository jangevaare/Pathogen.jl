@inline function _acquired_event(h, i, episode)
  k = 0
  for e in acquisitions(h,i)
    k += 1
    k == episode && return e
  end
  return nothing
end

function _recorded_source(links,child)
  for link in links
    link.child === child && return link.source
  end
  throw(ArgumentError("No recorded source for this acquisition"))
end

function _sampled_parent(d,e)
  parent = _recorded_source(d.sources,EpisodeID(e.individual,e.id))
  return isnothing(parent) ? 0 : parent.individual
end

# Event IDs identify episodes within a history. Across histories we
# compare the first, second, ... acquisition by each person instead.
# Entry episodes have ordinal zero and an outside source has no episode.
function _parent_ordinal(h,parent)
  iszero(parent.id) && return 0
  for (index,e) in enumerate(acquisitions(h,parent.individual))
    e.id == parent.id && return index
  end
  throw(KeyError(parent))
end

# A reader owns its scratch space. In particular, do not share it between
# parallel chains or retain any of it in a posterior result.
function _source_reader(fit,method=:conditional;roster=false)
  model = fit.problem.model
  # At roster scale, many eligible pairs can share a feature value
  # within one draw. A single recipient rarely amortizes a cache.
  roster && method === :conditional && (model = _with_rate_cache(model))
  n = length(model.initial)
  single = method === :conditional ? _require_sources(model) : nothing
  return (;model,single,buffer=_source_buffer(n),ordinals=zeros(Int,n))
end

function _sampled_sources(visit,state,episode,recipient,reader)
  h = state.history
  ordinal(parent) = _parent_ordinal(h,parent)
  if !isnothing(recipient)
    e = _acquired_event(h,recipient,episode)
    isnothing(e) && return
    child = EpisodeID(recipient,e.id)
    parent = _recorded_source(state.transmissions,child)
    visit(child,(_SourceLog(parent,0.),),ordinal)
    return
  end
  # Stored transmissions can be in any order. At a given ordinal there
  # is at most one child ID per person, irrespective of reinfections.
  selected = fill!(reader.buffer.active,0)
  counts = fill!(reader.ordinals,0)
  remaining = 0
  for e in acquisitions(h)
    i = e.individual
    counts[i] += 1
    if counts[i] == episode
      selected[i] = e.id
      remaining += 1
    end
  end
  for link in state.transmissions
    i = link.child.individual
    selected[i] == link.child.id || continue
    visit(link.child,(_SourceLog(link.source,0.),),ordinal)
    selected[i] = 0
    remaining -= 1
  end
  iszero(remaining) || throw(ArgumentError("No recorded source for a selected acquisition"))
  return
end

function _episode_sources(visit,fit,state,method,episode,recipient,reader,weights=_source_logs)
  method === :draw && return _sampled_sources(visit,state,episode,recipient,reader)
  h = state.history
  model = reader.model
  request = (person=recipient,episode=episode,ordinals=reader.ordinals)
  # A currently eligible parent is always in its most recent episode.
  ordinal(parent) = iszero(parent.id) ? 0 : reader.ordinals[parent.individual]
  supported = _walk_sources(model,h,state.parameters,request,nothing,reader.buffer,
                            reader.single,weights) do child,terms
    if model isa EpidemicModel{PhyloILM}
      # Compare replacement parents holding the other links fixed.
      # Impossible trees remain excluded even at sequence power zero.
      terms = _genetic_source_logs(model,h,state.parameters,state.transmissions,
                                   child,terms,nothing,fit.problem.target)
    end
    visit(child,terms,ordinal)
    return true
  end
  supported || throw(ArgumentError("No supported source for a selected acquisition"))
  return
end

function _source_answers!(out,fit,draw,questions,group,q,method,reader)
  if method === :draw
    event = _acquired_event(draw.history,q.person,q.episode)
    parent = isnothing(event) ? nothing : _sampled_parent(draw,event)
    for k in group
      other = (questions[k]::InfectedBy).other
      out[k] = isnothing(parent) ? missing : Float64(parent == other)
    end
    return
  end
  shares = fill!(reader.shares,0.)
  _episode_sources(fit,draw.state,method,q.episode,q.person,reader) do _,logs,ordinal
    for (origin,logprob) in logs
      person = isnothing(origin) ? 0 : origin.individual
      shares[person+1] += exp(logprob)
    end
  end
  acquired = reader.ordinals[q.person] >= q.episode
  for k in group
    other = (questions[k]::InfectedBy).other
    out[k] = acquired ? shares[other+1] : missing
  end
end

function _route_links(h,q)
  route,introduced = q.route,q.introduced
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

# Consume the rows for one child before reusing the buffer for the next.
function _read_sources(visit,reader,d,ids,weights=_source_logs)
  supported = _walk_sources(visit,reader.model,d.history,d.parameters,nothing,ids,
                            reader.buffer,reader.single,weights)
  supported || throw(ArgumentError("No supported source for an acquisition"))
end

function _multi_source_answer(fit,d,q::TransmissionRoute,method,reader)
  h = d.history
  incoming = _route_links(h,q)
  incoming === nothing && return missing
  if method === :draw
    n = count(link -> haskey(incoming,link.child) && incoming[link.child] === link.source,d.sources)
    return Float64(n == length(incoming))
  end
  # Without genetic evidence, source assignments factor by child within
  # this history. The route is the intersection of its required links.
  ids = Set(child.id for child in keys(incoming))
  logprobability = Ref(0.)
  _read_sources(reader,d,ids) do child,logs
    expected = incoming[child]
    slot = findfirst(row -> first(row) === expected,logs)
    logprobability[] += slot === nothing ? -Inf : last(logs[slot])
    return true
  end
  return exp(logprobability[])
end

function _cohort_question_limits(fit,q)
  from,to,cutoff = q.from,q.to,q.cutoff
  stop = cutoff === nothing ? _summary_end(fit) : cutoff
  upper = to === nothing ? stop : to
  upper <= stop && (from === nothing || from < upper) ||
    throw(ArgumentError("Use an increasing cohort interval ending on or before the cutoff"))
  return from,upper,stop
end

# Which children can be counted, which origins qualify, and how many
# episodes share the count? Entry episodes may be parents but are never
# in a cohort of follow-up acquisitions.
_count_definition(fit,h,q::IntroductionCount) = (origins=nothing,ids=nothing,denominator=1)
_in_cohort(::Nothing,origin) = origin === nothing
_in_cohort(cohort,origin) = origin !== nothing && origin.id in cohort
function _count_definition(fit,h,q::ReproductionNumber)
  from,to,cutoff = _cohort_question_limits(fit,q)
  # Occurrence IDs are unique across the entire history. Zero identifies
  # entry episodes and is never among the dated acquisitions.
  cohort = _compact_ids(h.events) ? BitSet() : Set{Int}()
  children = empty(cohort)
  for event in acquisitions(h)
    event.time > cutoff && break
    push!(children,event.id)
    if (isnothing(from) || from < event.time) && event.time <= to
      push!(cohort,event.id)
    end
  end
  return (origins=cohort,ids=children,denominator=length(cohort))
end

# Scaling first keeps the denominator finite. Without an origin prior
# these counts require no per-pair logarithms or exponentials.
function _cohort_probability(rates,origins,::typeof(_source_rates))
  peak = maximum(last,rates)
  part = total = 0.
  for (source,value) in rates
    weight = value/peak
    total += weight
    _in_cohort(origins,source) && (part += weight)
  end
  return part/total
end
function _cohort_probability(logs,origins,::typeof(_source_logs))
  probability = 0.
  for (source,logp) in logs
    _in_cohort(origins,source) && (probability += exp(logp))
  end
  return min(1.,probability)
end

function _each_child_probability(visit,reader,d,definition)
  weights = reader.model.tnprior === nothing ? _source_rates : _source_logs
  _read_sources(reader,d,definition.ids,weights) do _,rows
    visit(_cohort_probability(rows,definition.origins,weights))
    return true
  end
end

function _multi_source_answer(fit,d,q::Union{ReproductionNumber,IntroductionCount},method,reader)
  definition = _count_definition(fit,d.history,q)
  iszero(definition.denominator) && return missing
  if method === :draw
    children = count(d.sources) do link
      (isnothing(definition.ids) || link.child.id in definition.ids) &&
        _in_cohort(definition.origins,link.source)
    end
    return children/definition.denominator
  end
  total = Ref(0.)
  _each_child_probability(reader,d,definition) do probability
    total[] += probability
  end
  return total[]/definition.denominator
end

function _sampled_answer(fit,d,q::CustomQuestion)
  result = q.f(d)
  if ismissing(result)
    q.always_defined && throw(ArgumentError("$(q.label) returned missing with always_defined=true"))
    return missing
  end
  result isa Real && isfinite(Float64(result)) ||
    throw(ArgumentError("Return a finite real or missing from $(q.label)"))
  q.outcome === :binary && !(result in (0,1)) &&
    throw(ArgumentError("Return zero or one for a binary outcome in $(q.label)"))
  q.outcome === :count && !(isinteger(result) && result >= 0) &&
    throw(ArgumentError("Return a nonnegative integer count in $(q.label)"))
  return Float64(result)
end

function _sampled_answer(fit,d,q::ParameterValue)
  return Float64(getproperty(d.parameters,q.parameter))
end

_read_status(status, ::EverInfected) = status.acquired
_read_status(status, ::InfectiousAt) = status.infectious
_read_status(status, ::EpisodeCount) = status.episodes
function _sampled_answer(fit,d,q::_TimedQuestion)
  t = isnothing(q.time) ? _summary_end(fit) : q.time
  status = _person_draw(_stored_history(d),q.person,t)
  return Float64(_read_status(status,q))
end

function _sampled_answer(fit,d,q::InfectionDate)
  event = _acquired_event(d.history,q.person,q.episode)
  return isnothing(event) ? missing : event.time
end

function _sampled_answer(fit,d,q::InfectedBy)
  event = _acquired_event(d.history,q.person,q.episode)
  return isnothing(event) ? missing : Float64(_sampled_parent(d,event) == q.other)
end

function _sampled_answer(fit,d,q::Before)
  first = _acquired_event(d.history,q.person,q.episode)
  other = _acquired_event(d.history,q.other,q.other_episode)
  (isnothing(first) || isnothing(other)) && return missing
  return Float64(first.time < other.time)
end
_sampled_answer(fit,d,q::_MultipleSources) = _multi_source_answer(fit,d,q,:draw,nothing)

# These checks depend only on the study design and the evidence. Planning
# can perform them before any chain exists.
function _check_question(problem,q::ParameterValue)
  q.parameter in keys(problem.priors) ||
    throw(ArgumentError("No estimated parameter named $(q.parameter)"))
end

_check_question(problem,q::Union{CustomQuestion,IntroductionCount}) = nothing

function _check_episode(problem,person,episode)
  checkbounds(problem.model.initial,person)
  episode > 1 || return
  graph = problem.model.graph
  destinations = (edge.to for edge in graph.transitions if edge.acquisition)
  _can_reach_acquisition(graph,destinations,length(graph.states)) ||
    throw(ArgumentError("This disease process cannot cause a second acquisition"))
end

function _check_question(problem,q::Union{InfectedBy,InfectionDate,Before})
  _check_episode(problem,q.person,q.episode)
  q isa Before && _check_episode(problem,q.other,q.other_episode)
  q isa InfectedBy && q.other > 0 && checkbounds(problem.model.initial,q.other)
end

function _check_question(problem,q::TransmissionRoute)
  for (person,episode) in q.route
    _check_episode(problem,person,episode)
  end
end

function _check_question(problem,q::ReproductionNumber)
  for time in _cohort_question_limits(problem,q)
    isnothing(time) || _check_time(problem.model,time,:right)
  end
end

function _check_question(problem,q::_TimedQuestion)
  checkbounds(problem.model.initial,q.person)
  isnothing(q.time) || _check_time(problem.model,q.time,:right)
end

_estimator(fit::MCMC,q::InferenceQuestion,prefer_draw=false) =
  _estimator(fit.problem,q,prefer_draw)

function _estimator(problem::InferenceProblem,q::InferenceQuestion,prefer_draw=false)
  _check_question(problem,q)
  if q isa _SourceQuestion
    _require_sources(problem.model)
    if q.estimator === :draw && problem.model isa EpidemicModel{ILM}
      throw(ArgumentError("Use conditional source probabilities or explicitly augment an ILM with realizations"))
    end
  end
  return _choose_estimator(problem,q,prefer_draw)
end

_choose_estimator(problem,q::InferenceQuestion,prefer_draw) = :draw

function _choose_estimator(problem,q::_MultipleSources,prefer_draw)
  if q.estimator === :conditional && problem.model isa EpidemicModel{PhyloILM}
    throw(ArgumentError("Sequence evidence couples source assignments. Use retained links for this question"))
  end
  q.estimator === :auto || return q.estimator
  return problem.model isa EpidemicModel{ILM} ? :conditional : :draw
end

function _choose_estimator(problem,q::InfectedBy,prefer_draw)
  q.estimator === :auto || return q.estimator
  return prefer_draw && !(problem.model isa EpidemicModel{ILM}) ? :draw : :conditional
end

function _choose_estimator(problem,q::_StatusQuestion,prefer_draw)
  issue = _conditional_status_issue(problem,q.person)
  if q.estimator === :conditional && !isnothing(issue)
    throw(ArgumentError(issue))
  end
  q.estimator === :auto || return q.estimator
  return !prefer_draw && isnothing(issue) ? :conditional : :draw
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
    if (methods[j] === :draw && !(q isa InfectedBy)) || _multi_source_question(q)
      push!(groups,[j])
      continue
    end
    key = q isa InfectedBy ? (:source,q.person,q.episode,methods[j]) :
          (:status,q.person,q.time === nothing ? _summary_end(fit) : q.time)
    slot = get!(index,key,length(groups)+1)
    slot > length(groups) && push!(groups,Int[])
    push!(groups[slot],j)
  end
  return groups
end

function _answer_group!(out,fit,d,questions,step,reader,read_status)
  (;q,method,group) = step
  j = first(group)
  if _multi_source_question(q)
    out[j] = _multi_source_answer(fit,d,q,method,reader)
  elseif q isa InfectedBy
    _source_answers!(out,fit,d,questions,group,q,method,reader)
  elseif method === :draw
    out[j] = _sampled_answer(fit,d,q)
  else
    t = q.time === nothing ? _summary_end(fit) : q.time
    status = read_status(d,q.person,t)
    for k in group
      out[k] = questions[k] isa EverInfected ? status.ever : status.infectious
    end
  end
end

# Keep answers only within this traversal. Reuse a conditional answer
# across draws only when all its conditioning inputs are fixed by the fit.
function _answer_reader(fit,questions,methods; skip=nothing)
  # Freeze the reader inputs once. In particular, a live recorder must not
  # follow later changes to the plan's vectors midway through a chain.
  questions = collect(InferenceQuestion,questions)
  groups = _question_groups(fit,questions,methods,skip)
  # Resolve the representative question once. Repeated run-time indexing
  # into a heterogeneous tuple can box the entire request at each draw.
  steps = Tuple(map(groups) do group
    fixed = all(j -> !_multi_source_question(questions[j]) && methods[j] === :conditional &&
                     _known_constant(fit.problem,questions[j],methods[j]), group)
    j = first(group)
    (;q=questions[j],method=methods[j],group,fixed)
  end)
  out = fill!(Vector{Union{Missing,Float64}}(undef,length(questions)),missing)
  needs_status = any(s -> s.q isa _StatusQuestion && s.method === :conditional,steps)
  read_status = needs_status ? _status_reader(fit.problem) : nothing
  needs_sources = any(step -> step.q isa _SourceQuestion && step.method === :conditional,steps)
  roster = any(s -> s.q isa Union{IntroductionCount,ReproductionNumber} &&
                    s.method === :conditional,steps)
  reader = needs_sources ? (;_source_reader(fit;roster)...,shares=zeros(length(fit.model.initial)+1)) : nothing
  first_draw = Ref(true)
  return function (draw,cost=nothing)
    map(steps) do step
      step.fixed && !first_draw[] && return
      start = cost === nothing ? zero(UInt64) : time_ns()
      _answer_group!(out,fit,draw,questions,step,reader,read_status)
      cost === nothing || (cost[first(step.group)] += time_ns()-start)
      return nothing
    end
    first_draw[] = false
    return out
  end
end

# Specialize once on the reader selected for this batch of questions.
# Passing a large HistoryDraw through dynamic dispatch boxes every draw.
function _each_answer(visit,retained,reader)
  for (i,(chain,sweep,draw)) in enumerate(retained)
    visit(i,chain,sweep,reader(draw))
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
Pass the same plan and settings when resuming. For one local chain,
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
