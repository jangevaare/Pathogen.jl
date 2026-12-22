# The one-pass proposal includes dependent steps (in particular, restoring
# collapsed parents). It is a single transition as far as a schedule is concerned.
struct _ReportedSweep{D,C,O}
  dates::D
  covariance::C
  options::O
end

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
    Schedule(width::Real, extra_moves...; event_batches=1, risk_update=nothing,
             risk_covariance=nothing, substitution_covariance=nothing, ...)

Apply complete transitions in order. A random-person path move runs
`path_attempts` times at its position (default once). A targeted
`ConditionalPath(i)` runs once. Use a path move whenever the number
of episodes is uncertain. Each move must leave the intended distribution
invariant. An individual proposal or a raw edit is insufficient.

For fixed one-pass reports, start with the date proposal width or
[`SIRTimeGibbs`](@ref). The date, parameter and parent updates form one
complete step. Extra time and transmission moves follow it. The options
`condition_on_network` for TNILM and `DA_couple`, `split_parameters` for
PhyloILM have the meanings documented for [`iterate!`](@ref).
Supply proposal covariance matrices in prior order to replace the default
starting scales. Use zero rows and columns for singleton discrete priors
and a positive definite block for the other parameters. The substitution
matrix follows the rate prior order and omits the stationary frequencies. Set
`adapt_cov=0` when running to keep those matrices fixed. Use
`iterate!(rng, chain, fit, n, schedule)` for a single chain.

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

function _case_schedule(date,covariance,frozen; extra_moves=(),risk_update=nothing,kwargs...)
  options = merge((risk_update=risk_update,),(;kwargs...))
  moves = (_ReportedSweep(date,covariance,options),extra_moves...)
  return Schedule{typeof(moves)}(moves,0,false,frozen)
end

function _checked_covariance(matrix)
  matrix === nothing && return nothing
  matrix isa AbstractMatrix || throw(ArgumentError("Supply a proposal covariance matrix"))
  return _check_covariance(Matrix{Float64}(matrix))
end

function _check_covariance(cov)
  all(isfinite,cov) && issymmetric(cov) ||
    throw(ArgumentError("Use a finite symmetric proposal covariance"))
  free = _free_covariance_indices(cov)
  for i in axes(cov,1)
    if iszero(cov[i,i]) && !all(iszero,view(cov,i,:))
      throw(ArgumentError("A fixed parameter needs a zero covariance row and column"))
    end
  end
  block = length(free) == size(cov,1) ? cov : cov[free,free]
  isempty(free) || isposdef(block) ||
    throw(ArgumentError("Use a positive definite proposal covariance for the varying parameters"))
  return cov
end

function Schedule(width::Real, extra_moves...; event_batches::Integer=1,
                  risk_update=nothing, condition_on_network=nothing,
                  split_parameters=nothing, DA_couple=nothing,
                  risk_covariance=nothing, substitution_covariance=nothing)
  0 < Float64(width) < Inf || throw(ArgumentError("Use a positive finite date width"))
  event_batches >= 0 || throw(ArgumentError("Use a nonnegative number of date batches"))
  risk_update === nothing || risk_covariance === nothing ||
    throw(ArgumentError("A custom risk update supplies its own proposal"))
  options = (event_batches=Int(event_batches),risk_update=risk_update)
  condition_on_network === nothing || (options = merge(options,(condition_on_network=Bool(condition_on_network),)))
  split_parameters === nothing || (options = merge(options,(split_parameters=Bool(split_parameters),)))
  DA_couple === nothing || (options = merge(options,(DA_couple=Bool(DA_couple),)))
  risk = _checked_covariance(risk_covariance)
  genetic = _checked_covariance(substitution_covariance)
  cov = genetic !== nothing ? (risk,genetic) : risk !== nothing ? (risk,) : ()
  return _case_schedule(Float64(width),cov,false;extra_moves=extra_moves,options...)
end

_reported(s::Schedule) = !isempty(s.moves) && first(s.moves) isa _ReportedSweep
function _schedule_options(s::Schedule)
  _reported(s) || return NamedTuple()
  options = first(s.moves).options
  return length(s.moves) == 1 ? options : merge(options,(extra_moves=Base.tail(s.moves),))
end

# The previous plan views are also the arguments of the one-pass iterator.
function _schedule_arguments(s::Schedule)
  _reported(s) || return s.moves
  step = first(s.moves)
  return (step.covariance...,step.dates)
end

function _schedule(problem,moves,options,attempts,automatic,frozen)
  if problem isa _ReportedCases
    return _case_schedule(last(moves),Base.front(moves),frozen;options...)
  end
  return Schedule{typeof(moves)}(moves,attempts,automatic,frozen)
end

function _show_schedule(io,s)
  for move in s.moves
    if move isa _ReportedSweep
      print(io,"\n  One-pass sweep with ",move.dates)
    else
      print(io,"\n  ",_move_name(move))
      _random_path(move) && s.path_attempts != 1 && print(io," × ",s.path_attempts)
    end
  end
end

function Base.show(io::IO,s::Schedule)
  print(io, s.frozen ? "Frozen schedule" : "Schedule")
  _show_schedule(io,s)
end

function _check_transition(m::EpidemicModel{M}, move, reported::Bool) where M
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
  inner = move isa WithSources ? move.move : move
  if inner isa Union{ResamplePath,ConditionalPath}
    _path_source_block(m,inner.source_block)
  end
  inner isa ClockShift && M !== PhyloILM &&
    throw(ArgumentError("ClockShift needs a PhyloILM with an estimated clock"))
  if reported
    inner isa SIRTimeGibbs &&
      throw(ArgumentError("Use SIRTimeGibbs in place of the time standard deviation on a one-pass SIR fit"))
    inner isa Union{ResamplePath,ConditionalPath,UpdateParameters,RateScale,RateGibbs} &&
      throw(ArgumentError("Use extra_moves for dates and sources only. One-pass reports fix the case set."))
  end
  inner isa Union{_ReportedSweep,Schedule,AbstractMatrix,Real,Tuple} &&
    throw(ArgumentError("Supply individual complete moves"))
  return nothing
end

function _for_fit(fit::MCMC{DiseaseGraph},s::Schedule)
  for move in s.moves
    _check_transition(fit.model,move,false)
  end
  return s
end

function _check_prior_covariance(priors,n,cov,block)
  size(cov) == (n,n) || throw(DimensionMismatch("Check the $block covariance against the prior order"))
  for i in 1:n
    fixed = _fixed_gaussian_prior(priors[i],i,block)
    if fixed
      iszero(cov[i,i]) ||
        throw(ArgumentError("Fixed $block parameter $i needs a zero covariance row and column"))
    else
      cov[i,i] > 0 ||
        throw(ArgumentError("Varying $block parameter $i needs a positive proposal variance"))
    end
  end
  return _check_covariance(cov)
end

_check_risk_covariance(fit,cov) = _check_prior_covariance(fit.risk_priors,length(fit.risk_priors),cov,:risk)

function _check_substitution_covariance(fit,cov)
  priors = fit.substitution_model_prior
  n = _substitution_rate_count(fit.substitution_model,length(priors))
  return _check_prior_covariance(priors,n,cov,:substitution)
end

function _case_matrices(fit,cov,update)
  risk = if update !== nothing
    zeros(0,0)
  elseif isempty(cov) || first(cov) === nothing
    _initial_Σrp(fit)
  else
    _check_risk_covariance(fit,first(cov))
  end
  if fit.substitution_model === nothing
    length(cov) < 2 || throw(ArgumentError("Only a PhyloILM uses a substitution covariance"))
    return (risk,)
  end
  sm = length(cov) < 2 ? _initial_Σsm(fit) : _check_substitution_covariance(fit,last(cov))
  return risk,sm
end

function _for_fit(fit::MCMC{S,M},s::Schedule) where {S<:DiseaseStateSequence,M}
  if !isempty(s.moves) && first(s.moves) isa SIRTimeGibbs
    s = _case_schedule(first(s.moves),(),s.frozen;extra_moves=Base.tail(s.moves))
  end
  _reported(s) || throw(ArgumentError("Start a one-pass schedule with a date width or SIRTimeGibbs"))
  sweep = first(s.moves)
  opts = sweep.options
  sweep.dates isa SIRTimeGibbs && !(M === TNILM && S === SIR) &&
    throw(ArgumentError("Use SIRTimeGibbs with an SIR TNILM"))
  haskey(opts,:condition_on_network) && M !== TNILM &&
    throw(ArgumentError("Only a TNILM can choose whether to condition date batches on parents"))
  (haskey(opts,:DA_couple) || haskey(opts,:split_parameters)) && M !== PhyloILM &&
    throw(ArgumentError("Use DA_couple and split_parameters with a PhyloILM"))
  M === PhyloILM && opts.risk_update !== nothing &&
    (!haskey(opts,:split_parameters) || !opts.split_parameters) &&
    throw(ArgumentError("A PhyloILM risk_update requires split_parameters=true"))
  if !isempty(sweep.covariance)
    cov = _case_matrices(fit,sweep.covariance,opts.risk_update)
    s = _case_schedule(sweep.dates,cov,s.frozen;_schedule_options(s)...)
  end
  for move in Base.tail(s.moves)
    _check_transition(fit.model,move,true)
  end
  return s
end

# Prepare fixed covariance matrices once per call. Each chain learns
# its own adaptation state independently of these initial settings.
function _ready_schedule(fit,s::Schedule)
  _reported(s) || return s
  step = first(s.moves)
  cov = _case_matrices(fit,step.covariance,step.options.risk_update)
  cov === step.covariance && return s
  return _case_schedule(step.dates,cov,s.frozen;_schedule_options(s)...)
end

# Algorithms own their streams, targets and recording policies. All of
# them run the same complete transitions, with fresh scratch per block.
function _run_block!(rng,mc,problem::InferenceProblem,s::Schedule,target,n,save_every;
                     adapt_cov=0,adapt_until=0,regularization=1.e-6,
                     progress=false,channel=nothing,monitor=nothing)
  return _history_sweeps!(rng,mc,_with_target(problem,target),n,s.moves,
                          save_every,adapt_cov,adapt_until,Float64(regularization),
                          progress,channel,monitor,s.automatic_rates,s.path_attempts)
end

function _run_block!(rng,mc,fit::MCMC,s::Schedule,target,n,save_every;
                     adapt_cov=0,adapt_until=0,regularization=1.e-6,
                     progress=false,channel=nothing,monitor=nothing)
  step = first(s.moves)
  return _run_chain!(rng,mc,fit,n,step.covariance,step.dates,target;
                     save_every=save_every,adapt_cov=adapt_cov,adapt_until=adapt_until,
                     regularization=regularization,progress=progress,
                     progress_channel=channel,monitor=monitor,_schedule_options(s)...)
end

function _run_scheduled!(rng,fit,n,s::Schedule; progress::Bool=false,distributed::Bool=false,
                         save_every::Integer=1,adapt_cov::Int=100,adapt_until::Int=0,
                         regularization::Real=1.e-6,_recorder=nothing)
  save_every >= 0 || throw(ArgumentError("save_every must be nonnegative"))
  adapt_until >= 0 || throw(ArgumentError("Invalid adaptation cutoff"))
  adapt_cov >= 0 || _reported(s) || throw(ArgumentError("Invalid adaptation interval"))
  isfinite(regularization) && regularization >= 0 || throw(ArgumentError("Invalid regularization"))
  model, sweep = _model_only(fit), _ready_schedule(fit,s)
  return _advance_chains!(rng,fit,n,distributed,progress,_recorder) do stream, mc, show, channel, monitor
    _run_block!(stream,mc,model,sweep,GeneticTarget(),n,save_every;
                adapt_cov=adapt_cov,adapt_until=adapt_until,regularization=regularization,
                progress=show,channel=channel,monitor=monitor)
  end
end
