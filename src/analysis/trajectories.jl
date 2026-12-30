"""
    selected_histories(fit; burnin=1, thin=1)
    selected_histories(result::PosteriorResult)

Return the complete outbreaks behind a summary in their original order.
Each row gives its chain and sweep or particle and ancestor in `key`, its
`weight`, `logweight` and read-only `state`. A tempered run contributes only
cold draws. A particle population uses all particles and their own weights.
Passing a result preserves its original selection, including draws in which
the answer is undefined. No new dates or parents are drawn.
"""
function selected_histories(fit::MCMC; burnin=1, thin=1)
  retained = _retained(fit, burnin, thin)
  n = _retained_count(fit,burnin,thin)
  weight, logweight = inv(n), -log(n)
  row(chain,sweep,draw) = (; key=(; chain, sweep), weight, logweight, state=draw.state)
  # A flattened stream of chain draws does not expose its length.
  # Allocate once, without growing and copying whole states as it fills.
  rows = Vector{typeof(row(first(retained)...))}(undef,n)
  for (i,entry) in enumerate(retained)
    rows[i] = row(entry...)
  end
  return rows
end
selected_histories(fit::TemperedMCMC; kwargs...) = selected_histories(fit.cold; kwargs...)

function selected_histories(fit::ParticleFit)
  weights, logs = _particle_weights(fit)
  return [(; key=(particle=i, ancestor=fit.ancestors[i]), weight=weights[i],
           logweight=logs[i], state=draw.state) for (i, draw) in enumerate(fit.draws)]
end

function selected_histories(result::PosteriorResult)
  _check_result(result.fit,result)
  # The verified sample is already in retention order. Walk it directly
  # instead of looking each sweep up again by binary search.
  result.fit isa ParticleFit && return selected_histories(result.fit)
  return selected_histories(result.fit;result.selection.burnin,result.selection.thin)
end

"""
    outbreak_measures(history)

Count people and acquisition episodes during follow-up. The first
acquisition date excludes infections already present at entry. Peak
prevalence includes infectious people at entry. Its date is the first
time the maximum was reached, or `missing` if nobody was infectious.
Compute these measures separately within each draw before summarizing.
"""
function outbreak_measures(history::History)
  graph = history.graph
  people = BitSet()
  episodes = 0
  first_acquisition = missing
  infectious = _infectious_filter(graph.infectious)
  prevalence = count(state -> _is_infectious(infectious,state), history.initial)
  peak = prevalence
  peak_time = iszero(peak) ? missing : first(history.window)
  for (k, event) in enumerate(history)
    edge = transition(graph, event.transition)
    if edge.acquisition
      push!(people, event.individual)
      episodes += 1
      ismissing(first_acquisition) && (first_acquisition = event.time)
    end
    prevalence += _is_infectious(infectious,edge.to) - _is_infectious(infectious,edge.from)
    # A right-continuous state includes every jump at the same instant.
    k < length(history) && history.events[k+1].time == event.time && continue
    if prevalence > peak
      peak, peak_time = prevalence, event.time
    end
  end
  return (; people=length(people), episodes, first_acquisition, peak, peak_time)
end

"""
    outbreak_distribution(source, quantity; level=0.95, distribution=true, ...)

Measure each saved history before mixing across histories. Choose `:people`,
`:episodes`, `:first_acquisition`, `:peak` or `:peak_time`. The returned
[`PosteriorResult`](@ref) includes the probability that a date exists,
conditional intervals, and a weighted CDF in `distribution.cdf`. An absent
date is missing, even when other histories record it at time zero.
"""
function outbreak_distribution(source,quantity::Symbol;level=0.95,distribution=true,selection...)
  labels = (people="People with a new episode",episodes="New episodes",
            first_acquisition="First acquisition time",peak="Peak infectious count",
            peak_time="Time of peak prevalence")
  haskey(labels,quantity) || throw(ArgumentError("Unknown outbreak measure $quantity"))
  date = quantity in (:first_acquisition,:peak_time)
  conditioning = quantity === :first_acquisition ? "at least one new episode" :
                 quantity === :peak_time ? "someone was infectious" : "all histories"
  units = date ? "time units" : quantity === :episodes ? "episodes" : "people"
  q = CustomQuestion(labels[quantity],d -> getproperty(outbreak_measures(d.history),quantity);
                     outcome=date ? :continuous : :count,units,conditioning,always_defined=!date)
  if source isa PosteriorResult
    _check_result(source.fit,source)
    isempty(selection) || throw(ArgumentError("A result already specifies the selected histories."))
    return posterior(source.fit,q;source.selection.burnin,source.selection.thin,level,distribution)
  end
  return posterior(source,q;level,distribution,selection...)
end

"""
    state_probabilities(source; people=nothing, times=nothing, ...)

Return one row per person, time and disease state. `probability` is the
weighted frequency of that state in the saved histories after events at
that time. The estimator is always `:draw`. For each state, `with_episode`
is the joint probability of this state and infection at entry or by that
time. It separates susceptible people after recovery from those with no
episode in the study. The remaining probability in that state is
`without_episode`.

Within each person and time, `infectious` sums over infectious states and
`acquired` counts at least one follow-up acquisition. `ever_infected` also
includes infection active at entry. These three probabilities repeat on
each state row. Filter with a person number or a collection of numbers.
"""
function state_probabilities(source;people=nothing,times=nothing,selection...)
  rows = selected_histories(source;selection...)
  h = first(rows).state.history
  graph = h.graph
  roster = isnothing(people) ? collect(eachindex(h.initial)) :
           people isa Integer ? [people] : collect(people)
  !isempty(roster) && allunique(roster) || throw(ArgumentError("Select distinct people."))
  foreach(i -> checkbounds(h.initial,i),roster)
  start, stop = h.window
  grid = isnothing(times) ? collect(range(start,stop;length=101)) : collect(times)
  !isempty(grid) && issorted(grid) && allunique(grid) && start <= first(grid) && last(grid) <= stop ||
    throw(ArgumentError("Use increasing times within follow-up."))

  # Add each change at the first requested time that sees it. Cumulative
  # sums then give the whole curve without revisiting each saved history
  # for every person and time. Everyone starts in a known state.
  n, t = length(roster), length(grid)
  change = zeros(n,t,length(graph.states))
  known = similar(change)
  fill!(known,0.)
  acquired = zeros(n,t)
  at_entry = [h.initial[i] in graph.episode_states for i in roster]
  steps = [(graph.state_index[e.from],graph.state_index[e.to],e.acquisition)
           for e in graph.transitions]
  for (slot,i) in enumerate(roster)
    first_state = graph.state_index[h.initial[i]]
    change[slot,1,first_state] = 1.
    known[slot,1,first_state] = at_entry[slot]
  end
  seen = fill(false,n)
  function record!(event,slot,k,w)
    before, after, acquisition = steps[_transition_index(graph,event.transition)]
    change[slot,k,before] -= w
    change[slot,k,after] += w
    previous = seen[slot] || at_entry[slot]
    previous && (known[slot,k,before] -= w)
    (previous || acquisition) && (known[slot,k,after] += w)
    if acquisition && !seen[slot]
      acquired[slot,k] += w
      seen[slot] = true
    end
  end
  # A few people can use the history's per-person index. For larger
  # selections scan the event list and the time grid together in order.
  sparse = 4n < length(h.initial)
  if !sparse
    slots = zeros(Int,length(h.initial))
    for (slot,i) in enumerate(roster)
      slots[i] = slot
    end
  end
  for row in rows
    w = row.weight
    iszero(w) && continue
    fill!(seen,false)
    if sparse
      for (slot,i) in enumerate(roster)
        for event in events_for(row.state.history,i)
          event.time > last(grid) && break
          record!(event,slot,searchsortedfirst(grid,event.time;lt=(<)),w)
        end
      end
    else
      k = 1
      for event in row.state.history
        event.time > last(grid) && break
        slot = slots[event.individual]
        iszero(slot) && continue
        while grid[k] < event.time
          k += 1
        end
        record!(event,slot,k,w)
      end
    end
  end
  for values in (change,known,acquired)
    cumsum!(values,values;dims=2)
    clamp!(values,0.,1.)
  end
  infectious = [graph.state_index[s] for s in graph.infectious]
  return DataFrame([(; person=i,time=grid[k],state,probability=change[j,k,s],
                      with_episode=known[j,k,s],
                      without_episode=max(0., change[j,k,s] - known[j,k,s]),
                      acquired=acquired[j,k],
                      infectious=sum(view(change,j,k,infectious)),
                      ever_infected=at_entry[j] ? 1. : acquired[j,k],
                      estimator=:draw)
                    for (j,i) in enumerate(roster) for k in eachindex(grid)
                    for (s,state) in enumerate(graph.states)])
end

# A very short follow-up on a large calendar scale may round adjacent
# bin endpoints to the same time. Validate even generated incidence bins.
function _curve_grid(start,stop,times,quantity)
  times === nothing || return _bin_edges(times)
  grid = range(start,stop;length=101)
  return quantity === :incidence ? _bin_edges(grid) : collect(grid)
end

function _trajectory_values(history, quantity, state, grid)
  counts = Vector{Int}(undef,length(grid) - (quantity === :incidence))
  return _trajectory_values!(counts,history,quantity,state,grid)
end

function _trajectory_values!(counts, history, quantity, state, grid)
  if quantity === :incidence
    # Count every acquisition, regardless of its origin. There is no need
    # to augment an ILM with transmission links just to count new episodes.
    _check_followup(history,grid,false)
    fill!(counts,0)
    k = 1
    for event in acquisitions(history)
      event.time <= first(grid) && continue
      event.time > last(grid) && break
      while event.time > grid[k+1]
        k += 1
      end
      counts[k] += 1
    end
    return counts
  end
  quantity === :prevalence || throw(ArgumentError("Specify :prevalence or :incidence"))
  state === nothing || state in history.graph.states || throw(ArgumentError("Unknown state $state"))
  active = state === nothing ? _infectious_filter(history.graph.infectious) : state
  count_now = 0
  for x in history.initial
    count_now += _is_infectious(active,x)
  end
  cursor = 1
  for (k,time) in enumerate(grid)
    while cursor <= length(history) && history.events[cursor].time <= time
      edge = transition(history.graph, history.events[cursor].transition)
      count_now += _is_infectious(active,edge.to) - _is_infectious(active,edge.from)
      cursor += 1
    end
    counts[k] = count_now
  end
  return counts
end

function _trajectory_examples(source,examples,rng,rows,counts,quantity,state,grid)
  if examples isa RealizationSet
    result = examples.result
    run = source isa PosteriorResult ? source.fit : source
    _check_result(run,result)
    supported = filter(r -> isfinite(r.logweight),selected_histories(result))
    length(supported) == length(rows) && all(a.key == b.key && a.logweight == b.logweight
      for (a,b) in zip(supported,rows)) ||
      throw(ArgumentError("Choose examples from the same posterior sample as the curve."))
    return [(; key=e.key,history=e.state.history,counts=_trajectory_values(e.state.history,quantity,state,grid),
              e.stratum,e.basis,e.probability,e.log_probability) for e in examples]
  end
  examples isa Integer && examples >= 0 ||
    throw(ArgumentError("Supply a RealizationSet or a nonnegative number of curves."))
  iszero(examples) && return NamedTuple[]
  rng isa AbstractRNG ||
    throw(ArgumentError("Supply rng for random curves or pass a RealizationSet as examples."))
  choices = _supported_choices([row.weight for row in rows])
  return map(1:examples) do _
    i = _choose_supported(rng,choices)
    (; key=rows[i].key,history=rows[i].state.history,counts=counts[i,:],stratum=:all,basis=:all,probability=1.,log_probability=0.)
  end
end

# Reuse the order already needed for the equal-tail interval. Only store
# counts with support, even if the support has widely separated modes.
function _count_masses!(out,k,values,order,sorted_weights,rows)
  i = 1
  while i <= length(order)
    value = values[order[i]]
    j = i
    while j < length(order) && values[order[j+1]] == value
      j += 1
    end
    p = min(1.,sum(view(sorted_weights,i:j)))
    if p < floatmin(Float64)
      # An entire group of particles may have rounded to zero.
      lp = -Inf
      for h in i:j
        lp = _report_logadd(lp,rows[order[h]].logweight)
      end
      p = exp(lp)
    else
      lp = log(p)
    end
    push!(out.index,k)
    push!(out.count,value)
    push!(out.probability,p)
    push!(out.log_probability,lp)
    i = j+1
  end
end

"""
    epidemic_trajectory(fit_or_result; quantity=:prevalence, state=nothing,
                        times=nothing, level=0.95, distribution=false, examples=0, rng=nothing)

Compute the weighted mean and equal-tail pointwise credible band over
the same saved histories as [`selected_histories`](@ref). Prevalence
counts infectious people at each time unless `state` selects one stage.
Incidence counts new episodes in each `(left, right]` interval. Both
are counts, so no person-time denominator is implied. Provide a grid with
`times`, or use the default of 100 equal intervals across follow-up.

The returned `table` includes the observation times or bin edges. With
`distribution=true`, the additional `distribution` table gives each
supported integer `count`, its `probability` and its `log_probability`.
The probabilities sum to one separately at each time or within each bin.
Counts absent from a time or interval have no support in the selected
histories. A finite log probability can survive probability underflow.

Pass a [`RealizationSet`](@ref) as `examples` to retrieve exactly those
histories. Alternatively supply an explicit `rng` and a count to sample
curves with replacement by posterior weight. To illustrate a rare group,
use [`realizations`](@ref) with a named stratum. The band is pointwise.
Use [`outbreak_measures`](@ref) on each history
to study peak timing, which can differ from the peak of the mean curve.
"""
function epidemic_trajectory(source; quantity=:prevalence, state=nothing, times=nothing,
                             level=0.95, distribution::Bool=false, examples=0, rng=nothing,
                             selection...)
  tail = _credible_tail(level)
  quantity === :incidence && state !== nothing &&
    throw(ArgumentError("Incidence counts new episodes. Select a state for prevalence only."))
  rows = selected_histories(source; selection...)
  # Keep every row in the source table for auditing. Only supported
  # histories can supply an example curve or contribute to a band.
  filter!(row -> isfinite(row.logweight), rows)
  isempty(rows) && throw(ArgumentError("No supported histories are available for these curves."))
  start, stop = first(rows).state.history.window
  grid = _curve_grid(start,stop,times,quantity)
  start <= first(grid) && last(grid) <= stop || throw(ArgumentError("Use times within follow-up"))
  weights = [row.weight for row in rows]
  # The summaries consume a whole column at a time. Store each time slice
  # contiguously, avoiding a separate array per history.
  counts = Matrix{Int}(undef,length(rows),length(grid) - (quantity === :incidence))
  for (i,row) in enumerate(rows)
    _trajectory_values!(view(counts,i,:),row.state.history,quantity,state,grid)
  end
  table = quantity === :incidence ? DataFrame(left=grid[1:end-1], right=grid[2:end]) :
                                    DataFrame(time=grid)
  if distribution
    masses = (index=Int[], count=Int[], probability=Float64[], log_probability=Float64[])
  end
  averages, lower, upper = Float64[], Int[], Int[]
  equal = first(weights) >= floatmin(Float64) && all(==(first(weights)),weights)
  values = similar(weights,Int)
  order = equal ? eachindex(values) : similar(values)
  sorted_weights = equal ? weights : similar(weights)
  weighted, cumulative = similar(weights), similar(weights)
  for k in axes(counts,2)
    copyto!(values,view(counts,:,k))
    weighted .= values .* weights
    push!(averages,sum(weighted))
    # With equal weights the order within each count is immaterial,
    # and the same two ranks delimit the interval at every time.
    if equal
      sort!(values)
    else
      sortperm!(order,values)
      sorted_weights .= view(weights,order)
    end
    distribution && _count_masses!(masses,k,values,order,sorted_weights,rows)
    if !equal || k == 1
      cumsum!(cumulative,sorted_weights)
      cumulative[end] = 1.0
    end
    push!(lower, values[order[searchsortedfirst(cumulative, tail)]])
    push!(upper, values[order[searchsortedfirst(cumulative, 1-tail)]])
  end
  table.mean, table.lower, table.upper = averages, lower, upper
  paths = _trajectory_examples(source,examples,rng,rows,counts,quantity,state,grid)
  result = (; table, paths, quantity, state, level, window=(start, stop))
  distribution || return result
  support = table[masses.index, quantity === :incidence ? [:left,:right] : [:time]]
  support.count = masses.count
  support.probability = masses.probability
  support.log_probability = masses.log_probability
  return (; result..., distribution=support)
end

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

function _add_source_masses!(totals::AbstractMatrix,i,logs,ordinal,logweight)
  for (parent,logp) in logs
    j = isnothing(parent) ? 0 : parent.individual
    totals[j+1,i] = _report_logadd(totals[j+1,i],logweight+logp)
  end
end

function _add_source_masses!(totals::AbstractDict,i,logs,ordinal,logweight)
  for (parent,logp) in logs
    key = isnothing(parent) ? nothing : (parent.individual,ordinal(parent))
    totals[key] = _report_logadd(get(totals,key,-Inf),logweight+logp)
  end
end

function _collect_sources!(totals,used,occurrence,fit,rows,method,episode,recipient,
                           reader=_source_reader(fit,method))
  for row in rows
    isfinite(row.logweight) || continue
    _episode_sources(fit,row.state,method,episode,recipient,reader) do child,logs,ordinal
      i = child.individual
      used[i] += 1
      occurrence[i] = _report_logadd(occurrence[i],row.logweight)
      _add_source_masses!(totals,i,logs,ordinal,row.logweight)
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
  totals = isnothing(recipient) ? fill(-Inf,n+1,n) : Dict{_ParentEpisode,Float64}()
  used = zeros(Int,n)
  occurrence = fill(-Inf,n)
  _collect_sources!(totals,used,occurrence,fit,rows,method,episode,recipient)
  return map(people) do i
    # For equal weights, preserve the same fraction as posterior_estimates.
    fraction = run isa ParticleFit ? exp(min(0.,occurrence[i])) : used[i]/length(rows)
    logmass = run isa ParticleFit ? min(0.,occurrence[i]) : log(fraction)
    answer = (; recipient=i,episode,estimator=method,episode_override,estimator_override,
                 occurrence=fraction,log_occurrence=logmass)
    if isnothing(recipient)
      return (; answer...,log_joint_probabilities=view(totals,:,i))
    end
    probabilities = used[i] == 0 ? missing :
      Dict(parent => exp(min(0.,value-logmass)) for (parent,value) in totals)
    (; answer...,probabilities,
       joint_probabilities=Dict(parent => exp(value) for (parent,value) in totals),
       log_joint_probabilities=totals)
  end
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
  return only(_source_totals(source,person,episode,estimator;selection...))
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
  for answer in totals
    joint = _person_masses(answer.log_joint_probabilities,n)
    for j in 0:n
      k += 1
      logp = joint[j+1]
      recipient[k], episode[k], source[k] = answer.recipient, answer.episode, j
      estimator[k] = answer.estimator
      episode_override[k], estimator_override[k] = answer.episode_override, answer.estimator_override
      probability[k] = isfinite(answer.log_occurrence) ? exp(min(0.,logp-answer.log_occurrence)) : missing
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
function source_ranking(result::PosteriorResult;kwargs...)
  result.question isa InfectedBy || throw(ArgumentError("Supply an InfectedBy result."))
  answer = source_probabilities(result;kwargs...)
  table = _source_rows((answer,),length(result.labels))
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

"""
    epidemic_trajectory(history::History; quantity=:prevalence, state=nothing, times=nothing)

Count people in a given state or new episodes in one complete history.
With no grid, prevalence is reported at entry, after every change and at
the end of follow-up. Incidence uses the same bins as for a collection
of histories. A single trajectory has no posterior uncertainty band.
"""
function epidemic_trajectory(history::History; quantity=:prevalence, state=nothing, times=nothing)
  start, stop = history.window
  if quantity === :incidence
    isnothing(state) || throw(ArgumentError("Select a state for prevalence only."))
    grid = _curve_grid(start,stop,times,quantity)
    table = DataFrame(left=grid[1:end-1], right=grid[2:end])
  else
    grid = isnothing(times) ? unique([start; getfield.(history.events, :time); stop]) : _bin_edges(times)
    table = DataFrame(time=grid)
  end
  start <= first(grid) && last(grid) <= stop || throw(ArgumentError("Use times within follow-up"))
  table.count = _trajectory_values(history, quantity, state, grid)
  return (; table, quantity, state, window=history.window)
end

# A result fixes its sample even if a chain later continues. Its rows are
# ordered first by chain and then by sweep. Search just the selected chain
# so visiting each saved outbreak does not require rescanning every row.
function _in_result(result, selected)
  rows, key = result.draws, selected.key
  if result.fit isa ParticleFit
    index = key.particle
  else
    group = searchsorted(rows.chain, key.chain)
    isempty(group) && return false
    position = searchsortedfirst(view(rows.sweep, group), key.sweep)
    position > length(group) && return false
    index = group[position]
  end
  index in axes(rows,1) || return false
  row = rows[index,:]
  return _draw_key(result.fit,row) == key && row.weight == selected.weight &&
         row.logweight == selected.logweight
end

"""
    saved_outbreak(source, selected)

Inspect one row of `selected_histories(source)` as a complete outbreak.
Use the fit or posterior result that supplied this row. The saved key,
state and result selection must still match.
Reconstruct the genealogy from that state's own links when dated sequences
are present. A marginal fit has no assigned links. Use `realizations` with
an explicit random number generator to add them for illustration.
"""
function saved_outbreak(source, selected)
  run = source isa PosteriorResult ? source.fit : source
  key = selected.key
  expected = run isa ParticleFit ? (:particle,:ancestor) : (:chain,:sweep)
  keys(key) == expected && isfinite(selected.logweight) ||
    throw(ArgumentError("Choose a supported history from selected_histories(source)."))
  state = _draw_at(run,key).state
  state === selected.state ||
    throw(ArgumentError("This history does not belong to the supplied fit."))
  if source isa PosteriorResult
    _check_result(run,source)
    _in_result(source,selected) ||
      throw(ArgumentError("This history was not part of the selected posterior sample."))
  elseif source isa ParticleFit
    weights, logs = _particle_weights(source)
    logs[key.particle] == selected.logweight && weights[key.particle] == selected.weight ||
      throw(ArgumentError("The selected particle has a different weight in this population."))
  end
  fit = _analysis_fit(run)
  links = state.transmissions
  provenance = isnothing(links) ? :unavailable : :retained
  forest = fit.model isa EpidemicModel{PhyloILM} ? genealogy(fit, state) : nothing
  return OutbreakRealization(selected.key, selected.weight, selected.logweight, state,
                             links, forest, provenance, :all, :all, 1., 0., missing)
end
