# A custom move can declare that it can change the number of events
# for person i. A pin is an exact event time, so a fresh unconstrained
# path would have zero probability of satisfying it.
updates_path(move,i,pinned) = false
updates_path(::ResamplePath,i,pinned) = !pinned
updates_path(m::ConditionalPath,i,pinned) = m.individual in (0,i)
updates_path(m::WithSources,i,pinned) = updates_path(m.move,i,pinned)

_random_path(m) = m isa ResamplePath || (m isa ConditionalPath && m.individual == 0)
_random_path(m::WithSources) = _random_path(m.move)

"""
    Schedule(moves...; path_attempts=nothing)

Apply complete transitions in order. A random-person path move runs
`path_attempts` times at its position (default once). Each such move
visits hidden people in a fresh random order. If the count exceeds
the roster size, start another shuffle. Distinct random-person moves
have independent orders. A targeted `ConditionalPath(i)` runs once.
Use a path move whenever the number of episodes is uncertain. Each move
must leave the intended distribution invariant. An individual proposal
or a raw edit is insufficient.

Pass a schedule to `iterate!(fit, n, schedule)`, [`TemperedMCMC`](@ref) or
[`annealed_smc`](@ref), or attach questions with
`sampling_plan(fit, schedule, questions...)`. A schedule is independent of
chain state and random streams. A tuned schedule keeps its fixed settings.
"""
struct Schedule{T<:Tuple}
  moves::T
  path_attempts::Int
  automatic_rates::Bool
  frozen::Bool
  function Schedule{T}(moves::T, attempts, automatic_rates, frozen) where T
    new{T}(moves, attempts, automatic_rates, frozen)
  end
end

function Schedule(first_move, rest...; path_attempts=nothing)
  moves = (first_move,rest...)
  random = any(_random_path,moves)
  k = path_attempts === nothing ? Int(random) : path_attempts
  k isa Integer && !(k isa Bool) && (random ? 0 < k <= typemax(Int) : path_attempts === nothing) ||
    throw(ArgumentError("Set a positive path_attempts only for a random-person path update"))
  return Schedule{typeof(moves)}(moves,Int(k),false,false)
end

# A pilot changes the moves, keeping the original traversal and the
# distinction between automatic and explicitly supplied rate updates.
_with_moves(s::Schedule,moves;frozen) =
  Schedule{typeof(moves)}(moves,s.path_attempts,s.automatic_rates,frozen)

function _show_schedule(io,s)
  for move in s.moves
    print(io,"\n  ",_move_name(move))
    _random_path(move) && s.path_attempts != 1 && print(io," × ",s.path_attempts)
  end
end

function Base.show(io::IO,s::Schedule)
  print(io, s.frozen ? "Frozen schedule" : "Schedule")
  _show_schedule(io,s)
end

_inner_move(move) = move
_inner_move(move::WithSources) = move.move

function _check_transition(m::EpidemicModel{M}, move) where M
  if move isa WithSources
    M === ILM || throw(ArgumentError("WithSources needs a conventional ILM"))
    _require_sources(m)
    move.move isa WithSources && throw(ArgumentError("Already using temporary sources"))
  elseif M === ILM &&
         (move isa Union{LinkedShift,ReverseTransmission,SubtreeMove,ResampleSources,
                         JointIntroductions,ChangeSharedSource,SIRTimeGibbs} ||
          move isa PairTimeMove && move.linked)
    throw(ArgumentError("This move needs retained links or WithSources"))
  end
  inner = _inner_move(move)
  if inner isa Union{ResamplePath,ConditionalPath}
    _path_source_block(m,inner.source_block)
  end
  inner isa ClockShift && M !== PhyloILM &&
    throw(ArgumentError("ClockShift needs a PhyloILM with an estimated clock"))
  inner isa Union{Schedule,AbstractMatrix,Real,Tuple} &&
    throw(ArgumentError("Supply individual complete moves"))
  return nothing
end

function _for_fit(problem::InferenceProblem,s::Schedule)
  for move in s.moves
    _check_transition(problem.model,move)
  end
  return s
end

function _run_block!(rng,mc,problem::InferenceProblem,s::Schedule,target,n,save_every;
                     adapt_cov=0,adapt_until=0,regularization=1.e-6,
                     progress=false,channel=nothing,monitor=nothing)
  return _history_sweeps!(rng,mc,_with_target(problem,target),n,s.moves,
                          save_every,adapt_cov,adapt_until,Float64(regularization),
                          progress,channel,monitor,s.automatic_rates,s.path_attempts)
end

function _run_scheduled!(rng,fit,n,s::Schedule; progress::Bool=false,distributed::Bool=false,
                         threaded::Bool=false,
                         save_every::Integer=1,adapt_cov::Union{Int,Nothing}=nothing,
                         adapt_until::Union{Int,Nothing}=nothing,
                         regularization::Union{Real,Nothing}=nothing,_recorder=nothing)
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  adapt_until === nothing || adapt_until >= 0 || throw(ArgumentError("Invalid adaptation cutoff"))
  adapt_cov === nothing || adapt_cov >= 0 || throw(ArgumentError("Invalid adaptation interval"))
  regularization === nothing || (isfinite(Float64(regularization)) && regularization >= 0) ||
    throw(ArgumentError("Invalid regularization"))
  model = _model_only(fit)
  scheduler = _chain_scheduler(distributed,threaded)
  return _advance_chains!(rng,fit,n,scheduler,progress,_recorder) do stream, mc, show, channel, monitor
    _run_block!(stream,mc,model,s,model.target,n,save_every;
                adapt_cov=something(adapt_cov,mc.adaptation_interval),
                adapt_until=something(adapt_until,mc.adaptation_until),
                regularization=something(regularization,mc.adaptation_regularization),
                progress=show,channel=channel,monitor=monitor)
  end
end
