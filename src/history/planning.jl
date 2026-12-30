function SamplingPlan(problem,strategy,attempts,moves,options,questions,estimators,notes,frozen)
  schedule = _schedule(problem,moves,options,attempts,strategy !== :manual,frozen)
  return SamplingPlan(problem,strategy,schedule,questions,estimators,notes,nothing)
end

function Base.getproperty(plan::SamplingPlan,k::Symbol)
  k === :moves && return _schedule_arguments(plan.schedule)
  k === :options && return _schedule_options(plan.schedule)
  k === :path_attempts && return plan.schedule.path_attempts
  k === :frozen && return plan.schedule.frozen
  return getfield(plan,k)
end
Base.propertynames(plan::SamplingPlan,private::Bool=false) =
  (fieldnames(typeof(plan))...,:moves,:options,:path_attempts,:frozen)

function Base.show(io::IO, plan::SamplingPlan)
  print(io, "Sampling plan (",plan.strategy,plan.frozen ? ", frozen)" : ")")
  report = plan.assessment
  if report !== nothing && haskey(report,:status)
    print(io,"\n  Recommendation: ",report.status)
    if plan.starts !== nothing
      print(io," with ", length(plan.starts), " checked starting states, ",
            report.rounds, " complete rounds in ", round(report.elapsed;digits=3), " s")
      report.overrun > 0 && print(io, " (", round(report.overrun;digits=3), " s past the limit)")
    end
    sampler = report.sampler
    if sampler !== nothing
      print(io,"\n  Schedules: ",join(sampler.strategies,", "),
            ". Comparisons: ",sampler.schedule_comparisons," between schedules, ",
            sampler.estimator_comparisons," between estimator sets.")
      if !isempty(sampler.traces)
        print(io,"\n  Estimators tried: ",join(unique(sampler.traces.estimator),", "))
      end
      for row in eachrow(sampler.skipped)
        print(io,"\n  Excluded ",row.strategy,": ",row.reason)
      end
    end
  end
  _show_schedule(io,plan.schedule)
  for (q,estimator) in zip(plan.questions,plan.estimators)
    print(io, "\n  ",_question_label(q),"  ",estimator)
  end
  # Keep all question-specific reasons in the report. A full study can
  # have dozens of them, obscuring which schedule will actually run.
  for note in plan.notes
    startswith(note,"Candidate ") && continue
    print(io,"\n  ",note)
  end
end

function _check_plan(fit,plan)
  fit.problem.analysis_id == plan.problem.analysis_id || throw(ArgumentError("Make a plan for this fitted problem"))
end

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

# Ignore a structural zero when testing whether all potential causes
# are linear in the block. Never infer zeros by probing the current path.
function _possible_powers!(powers,r)
  r isa Real && iszero(r) && return
  if r isa SourceRates
    _possible_powers!(powers,r.external)
    _possible_powers!(powers,r.pair)
  elseif r isa RateFormula
    for t in r.terms
      iszero(t.scale) || push!(powers,t.powers)
    end
  else
    _register_rate!(powers,Symbol[],r)
  end
end

# When the only unknowns in a rate are its linear multipliers, extra
# conditional draws reuse every exposure and jump. Count the jumps that
# could switch terms, without evaluating rates on a pilot or current path.
# With uncertain coefficients each pass can require a new pair traversal.
function _allocation_passes(problem,spec)
  isempty(spec.inputs) || return 2
  competing = 0
  for (name,rate) in pairs(problem.model.rates)
    powers = Tuple[]
    if rate isa SourceRates
      _has_pairs(rate.external) && _possible_powers!(powers,rate.external)
      _possible_parents(rate) && _possible_powers!(powers,rate.pair)
    else
      _possible_powers!(powers,rate)
    end
    length(unique!(powers)) > 1 || continue
    competing += count(w -> w.transition === name,problem.constraints.windows)
  end
  return clamp(competing,2,16)
end

function _linear_block(rows,block)
  affected = false
  for powers in rows
    isempty(powers) && continue
    degrees = [count(k -> k in block,row) for row in powers]
    all(iszero,degrees) && continue
    all(==(1),degrees) || return false
    affected = true
  end
  return affected
end

# Test the public model, independently of any one simulated path. Opaque
# or parameter-dependent features can still use manual rate updates.
_auto_rate(x) = false
_auto_rate(x::Real) = iszero(x) || 2.0^-144 <= x <= 2.0^144
_auto_rate(x::Union{Matrix,Vector}) = all(_auto_rate,x)
_auto_rate(x::SparseMatrixCSC) = all(_auto_rate,nonzeros(x))
_auto_rate(r::RateFormula) = all(t -> _auto_rate(t.scale) && _auto_rate(t.coefficient),r.terms)
_auto_rate(r::SourceRates) = _auto_rate(r.external) && _auto_rate(r.pair)
_auto_rate(r::FactorizedRates) = _auto_rate(r.recipient) && _auto_rate(r.source)

# Choose once from the model and the stated priors. Switching to another
# transition according to a proposal's numerical success can change the law.
function _direct_domain(problem,spec)
  for k in spec.variables
    haskey(problem.parameters,k) || return false
    x = getproperty(problem.parameters,k)
    x isa Real && iszero(x) && !haskey(problem.priors,k) && continue
    x isa Real && 2.0^-144 <= x <= 2.0^144 || return false
    if haskey(problem.priors,k)
      d = getproperty(problem.priors,k)
      d isa Gamma || return false
      # Conservative screening for diffuse or singular priors. The
      # bounds concern representability and never truncate a prior.
      cdf(d,2.0^-144) < eps(Float64) && ccdf(d,2.0^144) < eps(Float64) || return false
    end
  end
  return true
end

function _direct_blocks(problem,notes)
  m, priors = problem.model, problem.priors
  steps = ()
  m.conditioning === :fixed && _fixed_evidence(problem.law) || return steps
  genetic = m isa EpidemicModel{PhyloILM}
  if genetic && (!(m.genetics.substitution isa NASM) || m.tnprior !== nothing)
    return steps
  end
  isempty(priors) && return steps
  any(_has_formula,values(m.rates)) && all(_auto_rate,values(m.rates)) || return steps
  spec = _rate_basis(m)
  spec === nothing && return steps
  if !_direct_domain(problem,spec)
    push!(notes,"A prior or rate scale needs a general parameter update.")
    return steps
  end
  candidates = Symbol[k for k in keys(priors)
                      if k in spec.variables && getproperty(priors,k) isa Gamma]
  isempty(candidates) && return steps
  rows = map(values(m.rates)) do r
    powers = Tuple[]
    _possible_powers!(powers,r)
    # Fixed parameters cannot change between starts. A rate with a
    # prior might leave zero on its very first update.
    filter!(row -> !any(k -> !haskey(priors,k) && iszero(getproperty(problem.parameters,k)),row), powers)
    powers
  end
  # Check the whole model after removing structural zeros. A zero on
  # just the current history may disappear when a path is updated.
  all(group -> all(row -> length(row) <= 1,group),rows) || return steps
  for k in copy(candidates)
    if _linear_block(rows,(k,))
      steps = (steps...,RateGibbs(k;condition_on_network=genetic))
      filter!(!=(k),candidates)
    end
  end
  for k in copy(candidates)
    k in candidates || continue
    for other in candidates
      k === other && continue
      if _linear_block(rows,(k,other))
        steps = (steps...,RateGibbs(k,other;condition_on_network=genetic))
        filter!(v -> v !== k && v !== other,candidates)
        break
      end
    end
  end
  if length(candidates) > 2 && _linear_block(rows,candidates)
    steps = (steps...,RateScale(candidates...;condition_on_network=genetic))
    push!(notes,"A common scale changes all rates together. Separate proposals update their ratios.")
  end
  isempty(steps) || push!(notes,"The selected rate blocks have linear hazards and independent Gamma priors.")
  return steps
end

function _generic_update(priors,block)
  finite = try
    all(k -> 0 < var(getproperty(priors,k)) < Inf,block)
  catch err
    err isa MethodError || rethrow()
    false
  end
  return UpdateParameters(;block=block,covariance=finite ? :prior : nothing)
end

function _plan_parameters(problem,notes,risk_update)
  substitution = problem.substitution_parameters
  steps = risk_update === nothing ? _direct_blocks(problem,notes) : ()
  estimated = Symbol[]
  for move in steps
    move isa RateGibbs && append!(estimated,move.block)
  end
  keys_left = [k for k in keys(problem.priors) if !(k in estimated)]
  # A random walk almost surely misses a discrete support point. Keep the
  # original prior order within each block and leave point masses alone.
  discrete = Tuple(k for k in keys_left if problem.priors[k] isa DiscreteUnivariateDistribution &&
                   !_point_prior(problem.priors[k]) && (risk_update === nothing || k in substitution))
  isempty(discrete) || (steps = (steps..., UpdateParameters(; block=discrete)))
  remaining = filter(k -> !(k in discrete) && !_point_prior(problem.priors[k]), keys_left)
  sub = Tuple(k for k in remaining if k in substitution)
  risk = Tuple(k for k in remaining if !(k in substitution))
  isempty(sub) || (steps = (steps...,_generic_update(problem.priors,sub)))
  if risk_update !== nothing
    isempty(risk) && throw(ArgumentError("A risk update needs a nonsubstitution prior"))
    steps = (steps...,UpdateParameters(risk_update;block=risk))
  elseif !isempty(risk)
    steps = (steps...,_generic_update(problem.priors,risk))
  end
  return steps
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

# Bound the grid before sampling. The same time can be a visit, a change
# in exposure and an boundary of an event window. Count it only once, and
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

function _plan_paths(problem,questions,strategy,notes,max_grid,attempts)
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
    count = attempts == 1 ? "one path attempt" : "$attempts path attempts"
    roster = n == 1 ? "The same person is always selected." :
             "Select uniformly from $n hidden people with replacement."
    push!(notes,"Each sweep makes $count. $roster")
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

function _plan_estimates(fit,questions,notes;prefer_draw=false)
  methods = Symbol[_estimator(fit,q,prefer_draw) for q in questions]
  if any(j -> methods[j] === :conditional && questions[j] isa Union{EverInfected,InfectiousAt},
         eachindex(methods))
    push!(notes,"Status probabilities average over the person's compatible paths using all visits.")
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
at the start of each sweep (default one). Each attempt selects one hidden
person independently and uniformly. A person can be selected twice or
missed. Other moves still run once per sweep. `plan.path_attempts` gives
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
the rates together after any of these date passes. The planner uses two
allocation passes when estimating coefficient inputs. Otherwise it uses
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
  choice, paths = _plan_paths(problem,questions,strategy,notes,max_grid,attempts)
  allocation = choice in (:sir,:case_pass,:case_sources) && risk_update === nothing ?
               _allocation_basis(problem) : nothing
  parameters = if allocation !== nothing
    passes = _allocation_passes(problem,allocation)
    push!(notes,"Allocate jumps among additive hazards and draw their linear rates conditionally in $passes passes.")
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
  return SamplingPlan(problem,choice,attempts,steps,NamedTuple(),questions,estimators,notes,false)
end

sampling_plan(fit::MCMC, args...; kwargs...) = sampling_plan(fit.problem,args...;kwargs...)

function sampling_plan(problem::InferenceProblem, schedule::Schedule, qs::InferenceQuestion...)
  sweep = _for_fit(problem,schedule)
  notes = ["Manual schedule. Check coverage of dates, links, parameters and episode counts."]
  questions = InferenceQuestion[qs...]
  estimators = _plan_estimates(problem,questions,notes)
  return SamplingPlan(problem,:manual,sweep,questions,estimators,notes,nothing)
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
