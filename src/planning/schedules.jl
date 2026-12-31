function _decomposed(m)
  return all(!edge.acquisition || r isa SourceRates
             for (edge,r) in zip(m.graph.transitions,values(m.rates)))
end

# Rule out structural zeros without probing a callback on one history.
_has_pairs(x) = true
_has_pairs(x::Real) = !iszero(x)
_has_pairs(x::Vector{<:Real}) = any(v -> !iszero(v),x)
_has_pairs(x::FactorizedRates) = _has_pairs(x.recipient) && _has_pairs(x.source)
_has_pairs(x::Matrix{<:Real}) = any(i != j && !iszero(x[j,i]) for i in axes(x,2) for j in axes(x,1))
_has_pairs(x::SparseMatrixCSC) = any(rowvals(x)[k] != i && !iszero(nonzeros(x)[k])
                                      for i in axes(x,2) for k in nzrange(x,i))
_has_pairs(x::RateFormula) = any(!iszero(t.scale) && _has_pairs(t.coefficient) for t in x.terms)

function _possible_parents(r::SourceRates)
  _has_pairs(r.pair) || return false
  return r.candidates === nothing ||
         any(j != i for (i,js) in enumerate(r.candidates) for j in js)
end

function _linked_possible(m)
  _decomposed(m) && !isempty(m.graph.infectious) || return false
  for (edge,r) in zip(m.graph.transitions,values(m.rates))
    edge.acquisition && _possible_parents(r) && return true
  end
  return false
end

# Choose the people once from the questions and fixed study inputs.
# Choosing only among currently present or linked cases would change
# the probability of selecting the pair after a path edit.
_direction_question(q) = q isa Union{Before,InfectedBy,TransmissionRoute}

function _question_pair(qs, eligible)
  pair = nothing
  for q in qs
    _direction_question(q) || continue
    people = q isa TransmissionRoute ? first.(q.route) : (q.person,q.other)
    for j in 2:length(people)
      a,b = people[j-1],people[j]
      a > 0 && b > 0 && eligible(a) && eligible(b) || continue
      candidate = minmax(a,b)
      pair === nothing || pair == candidate || return nothing
      pair = candidate
    end
  end
  return pair
end

_graph_focus(problem,qs) = _question_pair(qs,i -> i in problem.hidden)
function _focused_steps(pair,linked,notes; width=Inf)
  pair === nothing && throw(ArgumentError(
    "Use :focused for order or source questions about one pair of people with movable dates."))
  push!(notes,"Try two additional moves for people $(pair[1]) and $(pair[2]). Keep the general moves for everyone.")
  translation = PairTimeMove(:translate; linked=linked, pair=pair, width=width)
  return (translation, linked ? ReverseTransmission(pair=pair) : PairTimeMove(:gap;pair=pair))
end

# Random path selection is available only for uncertain histories on a
# fixed window. Zero describes a schedule with no such step. Never omit
# the path update when episode counts can change.
function _path_attempts(problem,requested)
  available = problem isa InferenceProblem && problem.model.conditioning === :fixed &&
              !_has_case_roster(problem) &&
              !isempty(problem.hidden)
  requested === nothing && return Int(available)
  available || throw(ArgumentError("path_attempts requires hidden paths on a fixed window"))
  requested isa Integer && !(requested isa Bool) && 0 < requested <= typemax(Int) ||
    throw(ArgumentError("Use a positive integer for path_attempts"))
  return Int(requested)
end

# A person misses a prefix of k distinct visits with probability 1-k/n.
function _untouched(n,passes,k=1)
  iszero(passes) && return 1.0
  k >= n && return 0.0
  return exp(passes*log1p(-k/n))
end

# Count every random-person path move, including those in a manual
# schedule. A targeted move has no uniform selection probability.
function _path_coverage(plan,sweeps)
  n = length(plan.problem.hidden)
  k = plan.path_attempts
  (n == 0 || k == 0) && return 0.,missing
  moves = count(_random_path,plan.moves)
  moves == 0 && return 0.,missing
  passes = moves * Float64(sweeps)
  return passes*k/n,_untouched(n,passes,k)
end

# Describe the assembled schedule once, including manual schedules
# that can contain both random and targeted path moves.
function _describe_paths!(plan)
  _,untouched = _path_coverage(plan,1)
  ismissing(untouched) && return plan
  n = length(plan.problem.hidden)
  k = plan.path_attempts
  count = k == 1 ? "one attempt" : "$k attempts"
  if n == 1
    push!(plan.notes,"Each random path move makes $count on the one hidden person.")
  else
    percent = round(Int,100*(1-untouched))
    push!(plan.notes,"Each random path move makes $count in shuffled order. " *
          "Expect to reach about $percent% of the $n hidden people per sweep before checking feasibility or acceptance.")
    n > 32 && k == 16 && push!(plan.notes,"The default caps each random path move at 16 attempts.")
  end
  return plan
end

# Bound the grid before sampling. The same time can be a visit, a change
# in exposure and a boundary of an event window. Count it only once, and
# only for the person being updated. Events on the current paths and random
# opportunities are still checked by _path_steps at every update.
function _fixed_grid_exceeds(problem, limit)
  m = problem.model
  # The right endpoint always occupies one place.
  length(m.changes) >= limit && return true
  available = limit - length(m.changes) - 1
  laws = _observations(problem.law,problem.data)
  g = m.genetics
  use_samples = g !== nothing && g.root !== :first_jump_reports
  possible = 2 * length(problem.constraints.windows) + (use_samples ? length(g.samples) : 0)
  for (law, _) in laws
    law isa VisitSchedule && (possible += length(law.visits))
  end
  possible <= available && return false

  a, b = m.window
  hidden = Set(problem.hidden)
  changes = Set(_time_key(t) for t in m.changes)
  dates = Dict{Int,Set{Float64}}()
  function over(i,t)
    a < t < b && i in hidden || return false
    time = _time_key(t)
    time in changes && return false
    individual = get!(Set{Float64},dates,i)
    push!(individual,time)
    return length(individual) > available
  end
  for (law, _) in laws
    law isa VisitSchedule || continue
    any(v -> over(v[1],v[2]),law.visits) && return true
  end
  for w in problem.constraints.windows
    (over(w.individual,w.lower) || over(w.individual,w.upper)) && return true
  end
  return use_samples && any(s -> over(s.individual,s.time),g.samples)
end

function _plan_paths(problem,questions,strategy,notes,max_grid)
  m = problem.model
  n = length(problem.hidden)
  fixed = m.conditioning === :fixed && !_has_case_roster(problem)
  pin = _hidden_pins(problem)
  order = any(_direction_question,questions)
  paired = n >= 2 && any(t -> t.acquisition,m.graph.transitions)
  max_grid > 0 || throw(ArgumentError("Use a positive max_grid"))
  crowded = fixed && n > 0 && strategy !== :forward && _fixed_grid_exceeds(problem,max_grid)
  if _unordered_dates(problem) !== nothing
    strategy in (:auto,:exchange) ||
      throw(ArgumentError("Choose :exchange for a known set of unassigned dates"))
    push!(notes,"Exchange two case histories while keeping the reported dates. Redraw parents given the new order.")
    return :exchange,(SwapPaths(),)
  end
  if strategy === :auto
    if n == 0
      strategy = :fixed
    elseif !fixed && _has_case_roster(problem) && _can_use_sir(problem) &&
           _date_table_fits(problem)
      strategy = :sir
    elseif _can_plan_case_sweep(problem)
      strategy = :case_pass
    elseif !fixed && any(rule -> rule.lower == rule.upper, _durations(problem.constraints))
      strategy = :dates
    elseif fixed && crowded && !pin
      strategy = :forward
      push!(notes,"The fixed dates alone would exceed max_grid for a conditional path.")
    elseif order && paired
      strategy = _linked_possible(m) ? :linked : :paired
    elseif !fixed
      strategy = :dates
    elseif pin || problem.law !== nothing || !isempty(problem.constraints) ||
           m isa EpidemicModel{PhyloILM} || any(q -> q isa Union{EverInfected,InfectiousAt},questions)
      strategy = :conditional
    else
      strategy = :forward
    end
  end
  if n == 0
    strategy === :fixed || throw(ArgumentError("There are no hidden paths to move"))
    push!(notes,"Every history is fixed. Status estimates describe the supplied histories.")
    return strategy,()
  end
  if strategy === :sir
    fixed && throw(ArgumentError("A date sweep alone cannot recover the unknown case count"))
    reason = _sir_exclusion(problem)
    reason === nothing || throw(ArgumentError(reason))
    step = SIRTimeGibbs(reversals=order ? min(n,100) : 0)
    push!(notes, "The case roster is known. Draw each SIR date given the current parents, then refresh the parents.")
    return :sir, (m isa EpidemicModel{ILM} ? WithSources(step) : step,)
  end
  if strategy in (:case_pass,:case_sources)
    reason = _case_exclusion(problem)
    reason === nothing || throw(ArgumentError(reason))
    linked = strategy === :case_sources
    push!(notes,"Visit every free date once in shuffled order within the current report and stage bounds.")
    push!(notes,linked ? "Hold a network fixed during the date pass, then redraw sources." :
                        "Integrate over possible sources as dates cross, then redraw retained links.")
    return strategy,(CaseTimeSweep(condition_on_network=linked),)
  end
  strategy in (:dates,:date_batch,:date_pass,:conditional,:forward,:paired,:linked,:focused) ||
    throw(ArgumentError("Unknown strategy for hidden histories"))
  steps = ()
  if fixed
    strategy in (:dates,:date_batch,:date_pass) && throw(ArgumentError("Include a path move for unknown episode counts"))
    if strategy === :forward
      pin && throw(ArgumentError("An exact date requires a conditional path construction"))
      steps = (ResamplePath(),)
      push!(notes,"A forward path uses incoming exposure. Acceptance includes the observations and effects on others.")
    else
      crowded && throw(ArgumentError(_GRID_CAPACITY))
      steps = (ConditionalPath(;max_grid=max_grid),)
      push!(notes,"A conditional path uses tests, exposure and the rest of the roster. Check the event count.")
    end
  else
    strategy in (:paired,:linked,:focused,:dates,:date_batch,:date_pass) ||
      throw(ArgumentError("Choose a date update for a known case series"))
    width = max((m.window[2]-m.window[1])/20,nextfloat(0.0))
    scan = strategy === :date_pass ? :pass : strategy === :date_batch ? :batch : :single
    steps = (ShiftEventTime(width;scan=scan),)
    push!(notes,"The records fix which events occurred. Move their dates while preserving exact durations.")
  end
  if strategy in (:paired,:linked,:focused)
    paired || throw(ArgumentError("Pair moves need at least two hidden people and an acquisition transition"))
    linked = strategy === :linked || (strategy === :focused && _linked_possible(m))
    extra = strategy === :focused ? _focused_steps(_graph_focus(problem,questions),linked,notes) : ()
    if !linked
      steps = (steps...,PairTimeMove(:translate),PairTimeMove(:gap),extra...)
      push!(notes,"Move dates together and separately change which acquisition came first.")
    else
      _require_sources(m)
      augment(move) = m isa EpidemicModel{ILM} ? WithSources(move) : move
      steps = (steps...,augment(LinkedShift()),augment(PairTimeMove(:gap;linked=true)),
               augment(ReverseTransmission()),map(augment,extra)...)
      if m isa EpidemicModel{PhyloILM}
        steps = (steps...,SubtreeMove())
      end
      push!(notes,m isa EpidemicModel{ILM} ?
        "Temporary parents identify related episodes and are discarded after each move." :
        "Linked shifts preserve gaps. Reversals and paired dates can switch direction.")
    end
  end
  return strategy,steps
end

_allocation_note(passes) =
  "Allocate jumps among additive hazards and draw their linear rates conditionally in $passes passes."

function _plan_estimates(fit,questions,notes;prefer_draw=false)
  methods = Symbol[_estimator(fit,q,prefer_draw) for q in questions]
  if any(j -> methods[j] === :conditional && questions[j] isa Union{EverInfected,InfectiousAt},
         eachindex(methods))
    push!(notes,"Status probabilities average over the person's compatible paths using all evidence.")
  end
  if any(q -> q isa Union{InfectionDate,Before,InfectedBy,TransmissionRoute},questions)
    push!(notes,"Check occurrence separately. Dates, order, sources and routes condition on the requested episodes.")
  end
  any(q -> q isa ReproductionNumber,questions) &&
    push!(notes,"Realized offspring per episode condition on a nonempty cohort. Check the cutoff for incomplete follow-up.")
  return methods
end

"""
    sampling_plan(fit, questions...; strategy=:auto, risk_update=nothing,
                  max_grid=100000, path_attempts=nothing, source_proposals=nothing)
    sampling_plan(fit, schedule::Schedule, questions...)
    sampling_plan(fit, moves::Tuple, questions...)
    iterate!([rng,] fit, n, plan; kwargs...)

Choose a complete sweep and estimators for [`InferenceQuestion`](@ref)s.
Inspect the returned plan before running it. A recommendation uses the
model, evidence and questions. It makes no claim about convergence.
Plans keep proposal covariances fixed by default. For an untuned plan,
set `adapt_until` to the number of warmup sweeps if desired.

For a graph with sequences, `source_proposals=k` uses the corrected
parent update with at most `k` alternative draws. Zero scores every parent.
For a graph, supply a tuple of moves to use a manual schedule with the
same estimators and pilot tools. Each listed move runs once in order.
As with an explicit tuple in [`iterate!`](@ref), ensure it reaches all
possible histories, including changes to episode counts if uncertain.

For graphs, `:forward` and `:conditional` pick whole-person updates.
With hidden paths on a fixed window, `path_attempts=k` makes `k` attempts
at the start of each sweep (default one). Visit a uniformly shuffled
list of hidden people, starting a new shuffle after each complete pass.
Other moves still run once per sweep. `plan.path_attempts` gives
the count, or zero when the schedule has no such move. Pass the complete
plan to `iterate!`. Its `moves` tuple lists the path move just once.

`:paired` adds paired translations and gap changes. `:linked` uses parents
to pick groups and attempt reversals. Linked ILM moves temporarily draw
sources and require a decomposition. All automatic schedules for hidden paths
with unknown counts include an event-count update. `:dates` applies when
the set of events is known. Compare one date per sweep with a random
batch (`:date_batch`) or a shuffled pass (`:date_pass`). With an empty hidden roster use `:fixed`. The safety limit
`max_grid` counts fixed boundaries, path events and auxiliary points. The
planner checks rate changes, the end of follow-up, visits, sample dates and
event windows. Current paths and random opportunities can still exceed the
limit during sampling. Increase it if this happens. No long path is censored.
For an automatically chosen rate block the event tables have an estimated
64 MiB budget. For a larger history a prior proposal with Metropolis
correction replaces the rate draw. Inspect [`move_diagnostics`](@ref).

When [`CaseReports`](@ref) identifies every event and the assumptions of
[`SIRTimeGibbs`](@ref) hold, the planner can select `:sir`. It uses this
dense table automatically up to 64 MiB per chain. Choose `:dates` to
use a random walk instead. An exact latent period moves as a single
time coordinate, including when exposure and onset coincide.

For a single pair of people in order or source questions, `:focused`
keeps the broad moves and adds two attempts on that pair each sweep.
Both people need movable paths. For recurrent disease, the extra moves
choose an acquisition per person uniformly across follow-up episodes.
[`tune_sampler`](@ref) compares schedules on private pilots before sampling.

For complete one-pass case records the planner can use [`CaseTimeSweep`](@ref).
`:case_pass` averages over sources and `:case_sources` conditions on a
network during the pass. Both visit every free date. When all three
passes are eligible, the default pilot compares these with `:sir`.
With compatible additive rate formulas, [`RateAllocation`](@ref) updates
the rates together after any of these date passes. The static plan uses
two allocation passes when estimating coefficient inputs. The default
pilot can also try six when you ask about one of those inputs. With only
linear rates to estimate the planner uses
the number of events with competing terms, bounded between two and 16.
An explicit `risk_update` takes precedence.
"""
function sampling_plan(problem::InferenceProblem{<:EpidemicModel{M}}, qs::InferenceQuestion...;
                       strategy::Symbol=:auto, risk_update=nothing, max_grid::Integer=100000,
                       path_attempts=nothing, source_proposals=nothing) where M
  attempts = _path_attempts(problem,path_attempts)
  notes = String[]
  questions = InferenceQuestion[qs...]
  estimators = _plan_estimates(problem,questions,notes)
  choice, paths = _plan_paths(problem,questions,strategy,notes,max_grid)
  allocation = choice in (:sir,:case_pass,:case_sources) && risk_update === nothing ?
               _allocation_basis(problem) : nothing
  parameters = if allocation !== nothing
    passes = _allocation_passes(problem,allocation)
    push!(notes,_allocation_note(passes))
    (RateAllocation(;passes),)
  else
    _plan_parameters(problem,notes,risk_update)
  end
  steps = (paths...,parameters...)
  if source_proposals !== nothing
    M === PhyloILM && source_proposals isa Integer && !(source_proposals isa Bool) &&
      0 <= source_proposals < typemax(Int) ||
      throw(ArgumentError("Use a nonnegative source_proposals for a genetic history model"))
  end
  if M === PhyloILM
    steps = (steps...,ResampleSources(proposals=something(source_proposals,0)))
    push!(notes,"Parent updates include the sequences. Conditional parent probabilities hold the other links fixed.")
  elseif M === TNILM
    # Marginal path and risk updates already draw every link before
    # returning. Date-only fits can require an explicit source update.
    refresh = any(x -> x isa Union{ResamplePath,ConditionalPath,UpdateParameters,RateGibbs,
                                   RateScale,SIRTimeGibbs,CaseTimeSweep,RateAllocation},steps)
    refresh || (steps = (steps...,ResampleSources()))
  end
  isempty(steps) && push!(notes,"No quantities require sampling. Summarize initialization with burnin=0.")
  plan = SamplingPlan(problem,choice,attempts,steps,NamedTuple(),questions,estimators,notes,false)
  return _describe_paths!(plan)
end

sampling_plan(fit::MCMC, args...; kwargs...) = sampling_plan(fit.problem,args...;kwargs...)

function sampling_plan(problem::InferenceProblem, schedule::Schedule, qs::InferenceQuestion...)
  sweep = _for_fit(problem,schedule)
  notes = ["Manual schedule. Check coverage of dates, links, parameters and episode counts."]
  questions = InferenceQuestion[qs...]
  estimators = _plan_estimates(problem,questions,notes)
  plan = SamplingPlan(problem,:manual,sweep,questions,estimators,notes,nothing)
  return _describe_paths!(plan)
end

function sampling_plan(problem::InferenceProblem, moves::Tuple, qs::InferenceQuestion...)
  isempty(moves) && throw(ArgumentError("Supply a nonempty schedule of complete moves"))
  return sampling_plan(problem,Schedule(moves...),qs...)
end

function _plan_options(fit,plan,kwargs)
  _check_plan(fit,plan)
  given = (;kwargs...)
  for k in keys(given)
    k in (:distributed,:threaded,:progress,:save_every,:_recorder) && continue
    k in (:adapt_cov,:adapt_until) && (!plan.frozen || given[k] == 0) && continue
    k === :regularization && !plan.frozen && continue
    throw(ArgumentError("Use a new schedule to change $k"))
  end
  defaults = plan.frozen ? (adapt_cov=0,adapt_until=0) : NamedTuple()
  return merge(defaults,given)
end

function _run_plan!(rng,fit,n,plan,kwargs)
  options = _plan_options(fit,plan,kwargs)
  return _run_scheduled!(rng,fit,n,plan.schedule;options...)
end

iterate!(rng::Union{Nothing,AbstractRNG},fit::MCMC,n::Integer,plan::SamplingPlan;kwargs...) =
  _run_plan!(rng,fit,n,plan,kwargs)
iterate!(rng::Union{Nothing,AbstractRNG},fit::MCMC,n::Integer,s::Schedule;kwargs...) =
  _run_plan!(rng,fit,n,sampling_plan(fit,s),kwargs)
iterate!(fit::MCMC,n::Integer,p::Union{Schedule,SamplingPlan};kwargs...) =
  iterate!(nothing,fit,n,p;kwargs...)
