# Pool only within-chain deviations. Between-chain differences in clock
# and dates may reflect different ancestries, or simply dispersed starts.
mutable struct _ClockMoments
  n::Int
  mean_date::Float64
  mean_rate::Float64
  dates::Float64
  rates::Float64
  cross::Float64
end
_ClockMoments() = _ClockMoments(0, 0., 0., 0., 0., 0.)

function _clock_observation!(m, date, lograte)
  dx, dy = date - m.mean_date, lograte - m.mean_rate
  m.n += 1
  m.mean_date += dx/m.n
  m.mean_rate += dy/m.n
  m.dates += dx*(date - m.mean_date)
  m.rates += dy*(lograte - m.mean_rate)
  m.cross += dx*(lograte - m.mean_rate)
end

function _clock_pilot(problem, clock, people)
  clock === nothing && return nothing
  clock isa Symbol || throw(ArgumentError("Give the clock parameter name or nothing"))
  if clock === :auto
    problem.model isa EpidemicModel{PhyloILM} || return nothing
    priors = problem.priors
    if priors isa NamedTuple
      haskey(priors,:clock) && !(problem.model.genetics.substitution isa NASM) || return nothing
    else
      _absolute_clock(problem.parameters.substitution, priors) || return nothing
    end
    clock = :clock
  end
  # Reuse the validation and episode selection of the eventual proposal.
  pilot = ClockShift(clock; slope=1., people=people)
  _move_kind(pilot, problem)
  return pilot
end

function _record_clock!(moments, move, problem, draw)
  h = draw.history
  selected = _clock_events(problem, h, _clock_people(move, problem))
  isempty(selected) && return
  rate = _clock_value(move, problem, draw.parameters)
  dates = [e.time for e in acquisitions(h) if haskey(selected,e.id)]
  _clock_observation!(moments, mean(dates), log(rate))
end

function _learn_clock(moments, move, threshold)
  df = sum(m -> max(0,m.n-1), moments)
  x, y = sum(m -> m.dates, moments), sum(m -> m.rates, moments)
  xy = sum(m -> m.cross, moments)
  valid = df > 1 && 0 < x < Inf && 0 < y < Inf && isfinite(xy)
  rho = valid ? clamp(xy/sqrt(x)/sqrt(y), -1., 1.) : missing
  slope = valid ? xy/x : missing
  # Bound a trial shift to two pilot standard deviations in time and
  # one log unit in clock rate. This does not constrain other proposals.
  width = valid ? min(2sqrt(x/df), 1/abs(slope)) : missing
  use = valid && abs(rho) >= threshold && 0 < abs(slope) < Inf && 0 < width < Inf
  step = use ? ClockShift(move.clock; slope=slope, width=width, people=move.people) : nothing
  return (name=move.clock, observations=sum(m -> m.n, moments), correlation=rho,
          slope=slope, width=width, move=step)
end

function _targeted_links(tables, threshold, max_pairs, max_sources)
  extra = Union{JointIntroductions,ResampleSources}[]
  for row in eachrow(tables.pairs)
    length(extra) < max_pairs && row.contrast >= threshold || break
    push!(extra, JointIntroductions(pair=(row.person1,row.person2),
                                    episodes=(row.episode1,row.episode2)))
  end
  ranks = Tuple{Float64,Int,Int}[]
  for row in eachrow(tables.conflicts)
    if !ismissing(row.source_gap) && row.source_gap >= threshold && row.source_gap > 0
      push!(ranks, (-row.source_gap,row.person,row.episode))
    end
  end
  sort!(ranks)
  for (_, i, k) in ranks[1:min(max_sources,length(ranks))]
    push!(extra, ResampleSources(i; episode=k))
  end
  return Tuple(extra)
end

function _transmission_plan(plan, steps, extras, notes)
  options = plan.options
  if plan.problem isa InferenceProblem
    steps = (steps..., extras...)
  else
    previous = haskey(options,:extra_moves) ? options.extra_moves : ()
    options = merge(options, (extra_moves=(previous...,extras...),))
  end
  return SamplingPlan(plan.problem,plan.strategy,plan.path_attempts,steps,options,
                      plan.questions,plan.estimators,notes,true)
end

_allzero(x) = false
_allzero(x::Real) = iszero(x)
_allzero(x::AbstractArray{<:Real}) = all(iszero, x)

function _possible_introductions(m)
  _linked_possible(m) || return false
  m.tnprior === nothing || !_allzero(m.tnprior.external) || return false
  return any(edge.acquisition && !_allzero(rate.external)
             for (edge,rate) in zip(m.graph.transitions,values(m.rates)))
end

"""
    tune_transmission([rng,] fit, [plan]; warmup=64, sweeps=128, max_pairs=2,
                      max_sources=2, max_cases=24, min_present=..., threshold=0.25,
                      clock=:auto, people=nothing, min_correlation=0.3)

Start with a TNILM or PhyloILM `sampling_plan(fit)` or supply your own
plan, including a frozen plan from [`tune_sampler`](@ref). Run a private
pilot for each initialized chain. Return a frozen `plan`, the pilot
`diagnostics`, `moves`, `clock` regression and `seeds`. Production
chains, saved draws and their adaptation statistics stay untouched.

Keep broad moves, add a proposal for shared parents versus two introductions
where structurally possible, and use [`transmission_diagnostics`](@ref)
to select up to `max_pairs` fixed pairs and `max_sources` individual
parents. The pilot requires a contrast or source gap of at least
`threshold` and at least `min_present` occurrences per compared chain
(default 10% of sweeps, minimum two). These rules screen for disagreement.
Use dispersed starts and check fresh chains.

For a graph clock named `clock` or a one-pass absolute JC69 rate, try a
joint shift if the within-chain correlation between the log clock and the
mean movable acquisition date reaches `min_correlation` in magnitude.
Specify another positive clock parameter by name or use `clock=nothing`
to disable this. Optionally restrict clock shifts to selected `people`.
One-pass fits need distinct dates and finite report windows for graph moves.
"""
function tune_transmission(rng::AbstractRNG, fit::MCMC{S,M}, plan::SamplingPlan=sampling_plan(fit);
                           warmup::Integer=64, sweeps::Integer=128, max_pairs::Integer=2,
                           max_sources::Integer=2, max_cases::Integer=24,
                           min_present::Integer=max(2,cld(sweeps,10)), threshold::Real=0.25,
                           clock=:auto, people=nothing, min_correlation::Real=0.3) where {S,M}
  M === ILM && throw(ArgumentError("A transmission pilot requires retained sources"))
  _check_plan(fit, plan)
  isempty(fit.markov_chains) && throw(ArgumentError("Start the fit before running a transmission pilot"))
  warmup >= 0 && sweeps >= 2 || throw(ArgumentError("Use nonnegative warmup and at least two sweeps"))
  0 <= threshold <= 1 && 0 <= min_correlation <= 1 ||
    throw(ArgumentError("Use thresholds between zero and one"))
  min(max_cases,max_pairs,max_sources) >= 0 && 1 <= min_present <= sweeps ||
    throw(ArgumentError("Check the screening limits and minimum number of draws"))
  model = _model_only(fit)
  pilots = _pilot_copy.(fit.markov_chains)
  problem = S === DiseaseGraph ? model : _course_problem(model, first(pilots))
  pilot = _clock_pilot(problem, clock, people)
  people !== nothing && pilot === nothing && throw(ArgumentError("Selecting people requires an estimated clock"))
  initial = plan.frozen ? plan.moves : _pilot_steps(model, plan)
  seeds = [rand(rng, UInt64) for _ in pilots]
  streams = MersenneTwister.(seeds)
  adapt = !plan.frozen && warmup > 0
  for (stream, mc) in zip(streams,pilots)
    _pilot_sweep!(stream, mc, model, warmup, plan, initial, adapt, nothing)
    empty!(mc.stats)
  end
  steps = adapt ? _freeze_steps(model, plan, initial, pilots) : initial
  traces = [_TransmissionTrace() for _ in pilots]
  moments = [_ClockMoments() for _ in pilots]
  for i in eachindex(pilots)
    monitor = function (d)
      _record_links!(traces[i], length(traces[i].sweeps)+1, d)
      pilot === nothing || _record_clock!(moments[i], pilot, problem, d)
    end
    _pilot_sweep!(streams[i], pilots[i], model, sweeps, plan, steps, false, monitor)
  end
  tables = _link_tables(traces, max_cases, min_present)
  notes = copy(plan.notes)
  length(pilots) == 1 && push!(notes,"One pilot chain cannot identify disagreements between starts.")
  extra = _targeted_links(tables, threshold, max_pairs, max_sources)
  if _possible_introductions(problem.model) && maximum(tables.trace.acquisitions) >= 2
    extra = (JointIntroductions(), extra...)
  end
  clock_fit = pilot === nothing ? nothing : _learn_clock(moments, pilot, min_correlation)
  if clock_fit !== nothing
    if clock_fit.move === nothing
      push!(notes,"The pilot did not identify a joint date and clock shift.")
    else
      extra = (extra...,clock_fit.move)
    end
  end
  for move in extra
    push!(notes, "Pilot added " * _move_name(move) * ".")
  end
  push!(notes,"Pilot choices are frozen. Check introductions, parent switches and dates again in production.")
  result = _transmission_plan(plan, steps, extra, notes)
  return (plan=result, diagnostics=tables, moves=move_diagnostics((markov_chains=pilots,)),
          clock=clock_fit, seeds=seeds)
end

tune_transmission(fit::MCMC, args...; kwargs...) =
  tune_transmission(_default_rng(), fit, args...; kwargs...)
