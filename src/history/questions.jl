"""
    InferenceQuestion(:ever, i; time=nothing, estimator=:auto)
    InferenceQuestion(:infectious, i; time=nothing, estimator=:auto)
    InferenceQuestion(:episodes, i; time=nothing)
    InferenceQuestion(:date, i; episode=1)
    InferenceQuestion(:order, i, j; episode=1, other_episode=1)
    InferenceQuestion(:source, i, j; episode=1, estimator=:auto)
    InferenceQuestion(:parameter, :beta)

A quantity to estimate from a fit. Person indices refer to the roster.
Count acquisitions during follow-up, excluding infections already present
at entry. The default time is the end of follow-up. `:date` conditions on
the requested episode occurring. `:order` asks whether i acquired before j,
given that both episodes occurred. `:source` asks whether person j (any
episode) infected i, given the specified acquisition of i. Use j=0 for
external pressure. A source question needs decomposed rates.

Choose `estimator=:draw` for a sampled value or `:conditional` for averaging
over a supported person path or parent. The default `:auto` uses a
conditional calculation when available. See [`sampling_plan`](@ref).
"""
struct InferenceQuestion
  kind::Symbol
  person::Int
  other::Int
  time::Union{Nothing,Float64,BigFloat}
  episode::Int
  other_episode::Int
  parameter::Union{Nothing,Symbol}
  estimator::Symbol
  function InferenceQuestion(kind::Symbol, i::Integer, j::Integer=-1;
                             time=nothing, episode::Integer=1, other_episode::Integer=1,
                             estimator::Symbol=:auto)
    kind in (:ever,:infectious,:episodes,:date,:order,:source) ||
      throw(ArgumentError("Choose a status, date, order, episode count or source"))
    estimator in (:auto,:conditional,:draw) || throw(ArgumentError("Unknown estimator"))
    i > 0 && episode > 0 && other_episode > 0 ||
      throw(ArgumentError("Use positive person and episode indices"))
    if kind === :order || kind === :source
      j != i && (j > 0 || kind === :source && j == 0) ||
        throw(ArgumentError("Supply another person or use zero for an external source"))
    elseif j != -1
      throw(ArgumentError("Only order and source questions use a second person"))
    end
    time === nothing || (kind in (:ever,:infectious,:episodes) && isfinite(time)) ||
      throw(ArgumentError("Supply a finite time only for status or count questions"))
    episode == 1 || kind in (:date,:order,:source) ||
      throw(ArgumentError("Status and count questions refer to all episodes through the query time"))
    other_episode == 1 || kind === :order || throw(ArgumentError("Use other_episode only for order"))
    when = time === nothing ? nothing : time == Float64(time) ? Float64(time) : convert(BigFloat,time)
    return new(kind,i,j,when,episode,other_episode,nothing,estimator)
  end
  function InferenceQuestion(kind::Symbol, name::Symbol)
    kind === :parameter || throw(ArgumentError("Specify :parameter and a prior name"))
    return new(kind,0,0,nothing,1,1,name,:draw)
  end
end

function _question_label(q)
  q.kind === :parameter && return string(q.parameter)
  label = string(q.kind,"(",q.person)
  if q.kind in (:date,:order,:source)
    label *= string("#",q.episode)
  end
  if q.kind === :order
    label *= string(", ",q.other,"#",q.other_episode)
  elseif q.kind === :source
    label *= string(" from ",q.other == 0 ? "outside" : q.other)
  end
  q.time === nothing || (label *= string(" at ",q.time))
  return label*")"
end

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
  m = _draw_model(fit,h,p)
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

function _sampled_answer(fit,d,q)
  if q.kind === :parameter
    j = findfirst(==(q.parameter),_draw_names(fit,d.parameters))
    return _draw_values(fit,d.parameters)[j]
  end
  if q.kind in (:infectious,:ever,:episodes)
    t = q.time === nothing ? _summary_end(fit) : q.time
    info = _person_draw(getfield(d,:history),q.person,t)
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

function _check_question(fit::MCMC{S,M}, q) where {S,M}
  if q.kind === :parameter
    if S === DiseaseGraph
      names = keys(fit.problem.priors)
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
  checkbounds(_roster(fit),q.person)
  q.other > 0 && checkbounds(_roster(fit),q.other)
  if S === DiseaseGraph
    q.time === nothing || _check_time(fit.problem.model,q.time,:right)
    q.kind === :source && _require_sources(fit.problem.model)
  elseif q.episode != 1 || q.other_episode != 1
    throw(ArgumentError("One-pass fits have at most one follow-up episode per person"))
  end
  if q.kind === :source && q.estimator === :draw && M === ILM
    throw(ArgumentError("Use conditional source probabilities or sample_sources for an ILM"))
  end
end

function _estimator(fit::MCMC{S,M}, q, prefer_draw=false) where {S,M}
  _check_question(fit,q)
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
    if methods[j] === :draw
      push!(groups,[j])
      continue
    end
    q = questions[j]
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
  if methods[j] === :draw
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
    all(j -> methods[j] === :conditional &&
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

"""
    question_draws(fit, plan; burnin=1, thin=1)

Return one row per question and saved state. Use `chain` and `sweep`
for diagnostics. A missing value means that a conditioning episode was
absent in that draw. Preserve these rows when estimating its probability
or computing Monte Carlo errors for conditional means.
"""
function question_draws(fit::MCMC,plan;burnin::Integer=1,thin::Integer=1)
  _check_plan(fit,plan)
  isempty(plan.questions) && throw(ArgumentError("Select at least one question"))
  chain, sweep, index = Int[], Int[], Int[]
  results = Union{Missing,Float64}[]
  answers = _answer_reader(fit,plan.questions,plan.estimators)
  for (c,s,d) in _retained(fit,burnin,thin)
    v = answers(d)
    for j in eachindex(v)
      push!(chain,c)
      push!(sweep,s)
      push!(index,j)
      push!(results,v[j])
    end
  end
  return _question_frame(plan,chain,sweep,index,results)
end

function _question_frame(plan,chain,sweep,index,values)
  labels = map(_question_label,plan.questions)
  return DataFrame(chain=chain,sweep=sweep,index=index,question=labels[index],
                   estimator=plan.estimators[index],value=values)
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
  model = typeof(fit)(fit.problem,similar(fit.markov_chains,0))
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
  return _question_frame(plan,chain,sweep,index,values)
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
keep any explicitly supplied RNG and reuse its advancing state. In the
one-pass interface a single serial chain otherwise uses Julia's default
RNG, which is outside the checkpoint. Other keywords go to [`iterate!`](@ref).
For long runs, process the returned table in chunks.
"""
question_draws!(rng::AbstractRNG,fit::MCMC,n::Integer,plan;every::Integer=1,
                save_every::Integer=0,kwargs...) =
  _stream_questions!(rng,fit,n,plan,every,save_every,kwargs)
question_draws!(fit::MCMC,n::Integer,plan;every::Integer=1,save_every::Integer=0,kwargs...) =
  _stream_questions!(nothing,fit,n,plan,every,save_every,kwargs)

"""
    posterior_estimates(fit, plan; burnin=1, thin=1)

Estimate each quantity in a [`sampling_plan`](@ref). `occurrence` is
the fraction of draws in which the required episodes exist. The estimate
averages over those draws. A flat trace can be a known probability, a
fixed path or a warning that a chain is stuck. Check individual traces
and agreement across chains before interpreting estimates.
"""
function posterior_estimates(fit::MCMC,plan;burnin::Integer=1,thin::Integer=1)
  _check_plan(fit,plan)
  n = length(plan.questions)
  n > 0 || throw(ArgumentError("Select at least one question"))
  means = zeros(n)
  counts = zeros(Int,n)
  changed = falses(n)
  ndraws = 0
  answers = _answer_reader(fit,plan.questions,plan.estimators)
  for (_,_,d) in _retained(fit,burnin,thin)
    ndraws += 1
    vals = answers(d)
    for j in 1:n
      x = vals[j]
      ismissing(x) && continue
      changed[j] |= counts[j] > 0 && x != means[j]
      counts[j] += 1
      delta = x - means[j]
      means[j] += isfinite(delta) ? delta/counts[j] : x/counts[j] - means[j]/counts[j]
    end
  end
  estimates = Union{Missing,Float64}[counts[j]==0 ? missing : means[j] for j in 1:n]
  status = [counts[j]==0 ? :absent : changed[j] ? :varied : :constant for j in 1:n]
  return DataFrame(question=map(_question_label,plan.questions),estimator=copy(plan.estimators),
                   estimate=estimates,occurrence=counts ./ ndraws,used=counts,
                   draws=fill(ndraws,n),trace=status)
end
