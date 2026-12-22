"""
    supports_tempering(move)

Whether a complete transition respects the genetic weight in its
inference problem. The default for user moves is false. Define a method
returning true only if the transition is valid for *every* supported
power, including zero. Use [`logtarget(problem, score)`](@ref logtarget)
in a custom Metropolis ratio. A callback for `UpdateParameters` always
receives the appropriate conditional density.
"""
supports_tempering(move) = false
supports_tempering(::Union{ResamplePath, ConditionalPath, SwapPaths, UpdateParameters,
                           RateGibbs, RateScale, ShiftEventTime, EventTimeGibbs,
                           ResampleSources, LinkedShift, ReverseTransmission, SubtreeMove,
                           PairTimeMove, JointIntroductions, ChangeSharedSource, ClockShift}) = true

function _powered_schedule(fit, plan)
  _check_plan(fit, plan)
  model = _model_only(fit)
  moves = plan.frozen ? plan.moves : _pilot_steps(model,plan)
  checked = model isa InferenceProblem ? moves :
            haskey(plan.options,:extra_moves) ? plan.options.extra_moves : ()
  for move in checked
    supports_tempering(move) || throw(ArgumentError(
      "$(_move_name(move)) must respect the genetic power. See supports_tempering."))
  end
  isempty(moves) && throw(ArgumentError("The schedule needs at least one complete move"))
  return (model=model, moves=moves, options=plan.options, attempts=plan.path_attempts,
          automatic=plan.strategy !== :manual)
end

# A block starts with fresh workspace, including upon exchange. Neither
# cached likelihoods nor parameter adaptation travel with an incoming state.
function _powered_block!(rng, mc, schedule, target, n, save_every)
  model = schedule.model
  if model isa InferenceProblem
    return _history_sweeps!(rng,mc,_with_target(model,target),n,schedule.moves,
                            save_every,0,0,1.e-6,false,nothing,nothing,
                            schedule.automatic,schedule.attempts)
  end
  return _run_chain!(rng,mc,model,n,Base.front(schedule.moves),last(schedule.moves),target;
                     save_every=save_every,adapt_cov=0,adapt_until=0,
                     progress=false,schedule.options...)
end

mutable struct _ExchangeStats
  rounds::Int
  attempts::Vector{Int}
  accepted::Vector{Int}
  changed::Vector{Int}
  labels::Vector{Int}
  visited_cold::BitVector
  returning::BitVector
  trips::Vector{Int}
  measurements::Int
  mean::Vector{Float64}
  m2::Vector{Float64}
end

function _ExchangeStats(n)
  started = falses(n)
  started[1] = true
  return _ExchangeStats(0, zeros(Int,n-1), zeros(Int,n-1), zeros(Int,n-1), collect(1:n),
                        started, falses(n), zeros(Int,n), 0, zeros(n), zeros(n))
end

mutable struct _ReplicaLadder{C}
  replicas::Vector{C}
  rng::MersenneTwister
  stats::_ExchangeStats
end

"""
    TemperedMCMC([rng,] fit, [plan]; powers=(1,0.5,0.2,0), swap_every=5)

Start a separate group of replicas from each current PhyloILM chain.
Decreasing powers downweight the sequence likelihood alone. Power one
is the desired posterior. At zero, the epidemic, observations, parents,
prior and all hard support checks still apply, including the requirement
that the sequence likelihood be positive.

Supply a [`sampling_plan`](@ref), optionally from a private pilot. Its
proposal settings stay fixed. Pass the initial random stream to this
constructor. The input fit stays unchanged. Use `iterate!(run, n)` to
advance all replicas and `run.cold` as an ordinary fit for posterior
summaries. Use `run.plan` with this fit. Do not advance the cold fit
separately while continuing the run. Model data such as covariates and
observations are shared read-only. Callbacks must use the supplied
random generator and keep no external mutable state.

Each group records initialization at sweep zero. Only the cold chain
saves histories. The other replicas keep a restart state, random stream
and diagnostics. With `distributed=true`, complete groups can run on
different workers. See [`tempering_diagnostics`](@ref).
"""
struct TemperedMCMC{F,P,L}
  cold::F
  plan::P
  powers::Tuple{Vararg{Float64}}
  swap_every::Int
  ladders::Vector{L}
end

function _ladder_powers(powers)
  powers isa Union{Tuple,AbstractVector} && length(powers) >= 2 ||
    throw(ArgumentError("Supply at least two sequence powers"))
  b = Tuple(GeneticTarget(t).power for t in powers)
  first(b) == 1 && all(i -> b[i] < b[i-1], 2:length(b)) ||
    throw(ArgumentError("Start at one and give strictly decreasing powers down to zero or above"))
  return b
end

function _replica_ladder(rng, fit, mc, levels)
  start = _pilot_copy(mc)
  if start.tuning isa _CourseTuning
    # A one-pass fit can have had settings replaced since initialization.
    start.tuning.needs_replay = true
    _ensure_course_score!(start, fit)
  else
    d = start.current
    score = _fresh_history_score(fit.problem,d)
    isfinite(sum(score)) || throw(ArgumentError("The initial state needs a finite score"))
    start.current = HistoryDraw(d.history,d.parameters,d.sources,score)
  end
  replicas = [_checkpoint(start) for _ in 1:levels]
  for replica in replicas
    replica.chain_rng = MersenneTwister(rand(rng,UInt64))
  end
  first_replica = first(replicas)
  push!(first_replica.draws, _snapshot(first_replica.current))
  push!(first_replica.saved_sweeps, 0)
  return _ReplicaLadder(replicas, MersenneTwister(rand(rng,UInt64)), _ExchangeStats(levels))
end

# A compact fit supports replacement of its model properties. Take a
# private copy of the bindings without duplicating its population arrays.
_replica_problem(p::InferenceProblem) = p
_replica_problem(p::_CourseProblem) = typeof(p)((getfield(p,k) for k in fieldnames(typeof(p)))...)

function _private_plan(fit,plan)
  _check_plan(fit,plan)
  problem = _replica_problem(fit.problem)
  model = typeof(fit)(problem, similar(fit.markov_chains,0))
  schedule = SamplingPlan(problem,plan.strategy,plan.path_attempts,deepcopy(plan.moves),
                          deepcopy(plan.options),copy(plan.questions),copy(plan.estimators),
                          copy(plan.notes),plan.frozen)
  return model, schedule
end

function TemperedMCMC(rng::AbstractRNG, fit::MCMC{S,M}, plan::SamplingPlan=sampling_plan(fit);
                      powers=(1,0.5,0.2,0), swap_every::Integer=5) where {S,M}
  M === PhyloILM || throw(ArgumentError("Genetic tempering requires a PhyloILM"))
  isempty(fit.markov_chains) && throw(ArgumentError("Start the input chains first"))
  swap_every > 0 || throw(ArgumentError("Use a positive number of sweeps between exchanges"))
  betas = _ladder_powers(powers)
  cold, schedule = _private_plan(fit,plan)
  _powered_schedule(cold,schedule)
  ladders = [_replica_ladder(rng,cold,mc,length(betas)) for mc in fit.markov_chains]
  for ladder in ladders
    push!(cold.markov_chains, first(ladder.replicas))
  end
  return TemperedMCMC(cold, schedule, betas, Int(swap_every), ladders)
end
TemperedMCMC(fit::MCMC, plan::SamplingPlan=sampling_plan(fit); kwargs...) =
  TemperedMCMC(_default_rng(),fit,plan;kwargs...)

function Base.show(io::IO, run::TemperedMCMC)
  print(io,"TemperedMCMC with ",length(run.ladders)," independent groups at powers ",run.powers,
        ", exchanging every ",run.swap_every," sweeps")
end

_exchange_logratio(left, right, a, b) = (left - right) * (b.genetic - a.genetic)

function _exchange_states!(a, b)
  a.current, b.current = b.current, a.current
  if a.tuning isa _CourseTuning
    x, y = a.tuning, b.tuning
    x.network_logprobabilities, y.network_logprobabilities =
      y.network_logprobabilities, x.network_logprobabilities
  end
  return nothing
end

function _exchange_round!(ladder, powers)
  stats = ladder.stats
  stats.rounds += 1
  # With two levels the same pair can try every time. Otherwise the
  # disjoint pairings alternate using the absolute exchange number.
  start = length(powers) == 2 || isodd(stats.rounds) ? 1 : 2
  for i in start:2:(length(powers)-1)
    a, b = ladder.replicas[i], ladder.replicas[i+1]
    stats.attempts[i] += 1
    ratio = _exchange_logratio(powers[i], powers[i+1], a.current.score, b.current.score)
    if log(rand(ladder.rng)) < ratio
      stats.accepted[i] += 1
      stats.changed[i] += _state_changed(a.current,b.current)
      _exchange_states!(a,b)
      stats.labels[i], stats.labels[i+1] = stats.labels[i+1], stats.labels[i]
    end
  end
  # Count a full cold to hottest to cold trip. A replica starting hot
  # must first reach cold before it can begin such a trip.
  cold, hot = first(stats.labels), last(stats.labels)
  stats.visited_cold[cold] = true
  stats.returning[hot] = stats.visited_cold[hot]
  if stats.returning[cold]
    stats.trips[cold] += 1
    stats.returning[cold] = false
  end
  stats.measurements += 1
  for (i,mc) in enumerate(ladder.replicas)
    ll = mc.current.score.genetic
    delta = ll - stats.mean[i]
    stats.mean[i] += delta/stats.measurements
    stats.m2[i] += delta*(ll - stats.mean[i])
  end
  return nothing
end

function _ladder_checkpoint(ladder)
  return _ReplicaLadder(_checkpoint.(ladder.replicas),deepcopy(ladder.rng),deepcopy(ladder.stats))
end

function _resume_ladder!(ladder, result)
  foreach(_append_chunk!, ladder.replicas, result.replicas)
  ladder.rng, ladder.stats = result.rng, result.stats
  return nothing
end

function _run_ladder!(ladder, schedule, powers, every, n, save_every, channel)
  cold = first(ladder.replicas)
  remaining = n
  while remaining > 0
    count = min(remaining, every - mod(cold.iterations, every))
    for (i,mc) in enumerate(ladder.replicas)
      _powered_block!(mc.chain_rng,mc,schedule,GeneticTarget(powers[i]),count,
                      i == 1 ? save_every : 0)
    end
    if mod(cold.iterations,every) == 0
      _exchange_round!(ladder,powers)
      # The ordinary sweep can have recorded the pre-exchange state.
      # Save only the result of the full transition at this sweep.
      if !isempty(cold.saved_sweeps) && last(cold.saved_sweeps) == cold.iterations
        cold.draws[end] = _snapshot(cold.current)
      end
    end
    remaining -= count
    if channel !== nothing
      for _ in 1:count
        put!(channel,true)
      end
    end
  end
  return ladder
end

function _check_ladders(run)
  cold = run.cold.markov_chains
  length(cold) == length(run.ladders) || throw(ArgumentError("The number of cold chains changed"))
  for (mc, ladder) in zip(cold, run.ladders)
    first(ladder.replicas) === mc && all(r -> r.iterations == mc.iterations, ladder.replicas) ||
      throw(ArgumentError("Advance the full tempered run together. A cold chain has changed independently"))
  end
end

"""
    iterate!(run::TemperedMCMC, n; save_every=1, distributed=false, progress=false)

Advance each replica by `n` sweeps. Alternate disjoint pairs of neighbours
at multiples of `swap_every`. At a recording time, the cold chain saves
its state after any exchange. Give `save_every=0` for unrecorded warmup.
Every group keeps its own random streams across serial or distributed
continuation. Load Pathogen and any callbacks on the workers.
"""
function iterate!(run::TemperedMCMC, n::Integer; save_every::Integer=1,
                  distributed::Bool=false, progress::Bool=false)
  n >= 0 || throw(ArgumentError("Use a nonnegative number of sweeps"))
  save_every >= 0 || throw(ArgumentError("Use a nonnegative save_every"))
  _check_ladders(run)
  n == 0 && return run
  # Only the problem, schedule and restart states travel to a worker.
  # Commit the groups together after every job has succeeded.
  schedule = _powered_schedule(run.cold, run.plan)
  powers, every = run.powers, run.swap_every
  jobs = _ladder_checkpoint.(run.ladders)
  chunks = _chain_jobs(jobs,distributed,progress,n,"Tempered sweeps") do ladder, channel
    _run_ladder!(ladder,schedule,powers,every,n,save_every,channel)
  end
  foreach(_resume_ladder!,run.ladders,chunks)
  return run
end

"""
    tempering_diagnostics(run::TemperedMCMC)

Report neighbouring exchange attempts, acceptances and state changes
(`exchanges`), label positions and full round trips (`visits`), sequence
log likelihood summaries at exchange times (`levels`) and transition
counters by power (`moves`). A label follows a state across exchanges,
starting at the level with that number. A trip starts at power one,
visits the lowest power and reaches one again. These counters include
unrecorded sweeps. Check the actual dates, sources and parameters in
`run.cold` separately. Frequent exchanges alone do not imply mixing.
"""
function tempering_diagnostics(run::TemperedMCMC)
  _check_ladders(run)
  exchanges = DataFrame(chain=Int[], left=Float64[], right=Float64[], attempts=Int[],
                        accepted=Int[], changed=Int[], rate=Union{Missing,Float64}[])
  visits = DataFrame(chain=Int[], label=Int[], power=Float64[], visited_cold=Bool[],
                     returning=Bool[], round_trips=Int[])
  levels = DataFrame(chain=Int[], power=Float64[], measurements=Int[],
                     mean=Union{Missing,Float64}[], sd=Union{Missing,Float64}[])
  moves = DataFrame(chain=Int[], power=Float64[], move=String[], kind=Symbol[], attempts=Int[],
                    accepted=Union{Missing,Int}[], changed=Int[], infeasible=Int[], seconds=Float64[])
  for (c,ladder) in enumerate(run.ladders)
    s = ladder.stats
    for j in eachindex(s.attempts)
      rate = s.attempts[j] == 0 ? missing : s.accepted[j]/s.attempts[j]
      push!(exchanges,(c,run.powers[j],run.powers[j+1],s.attempts[j],s.accepted[j],s.changed[j],rate))
    end
    positions = invperm(s.labels)
    for (j,power) in enumerate(run.powers)
      push!(visits,(c,j,run.powers[positions[j]],s.visited_cold[j],s.returning[j],s.trips[j]))
      avg = s.measurements == 0 ? missing : s.mean[j]
      sd = s.measurements < 2 ? missing : sqrt(max(0.,s.m2[j]/(s.measurements-1)))
      push!(levels,(c,power,s.measurements,avg,sd))
    end
    for r in eachrow(move_diagnostics((markov_chains=ladder.replicas,)))
      push!(moves,(c,run.powers[r.chain],r.move,r.kind,r.attempts,r.accepted,r.changed,
                   r.infeasible,r.seconds))
    end
  end
  return (exchanges=exchanges, visits=visits, levels=levels, moves=moves)
end

# Use measured exchange frequencies while every gap sees traffic.
function _space_powers(powers, attempts, accepted)
  # Half a step limits the effect of noisy counts. The pseudo-counts
  # keep the calculation finite when all or none succeeded.
  cost = -log.((accepted .+ 1) ./ (attempts .+ 2))
  return _redistribute_powers(powers,cost,true)
end

function _redistribute_powers(powers, cost, damp)
  length(powers) == 2 && return powers
  total = cumsum(vcat(0.,cost))
  isfinite(last(total)) && last(total) > 0 || return powers
  b = collect(powers)
  for k in 2:(length(powers)-1)
    goal = last(total)*((k-1)/(length(powers)-1))
    j = searchsortedfirst(total,goal) - 1
    j >= 1 && cost[j] > 0 || return powers
    fraction = (goal - total[j])/cost[j]
    suggested = powers[j] + fraction*(powers[j+1] - powers[j])
    b[k] = damp ? (powers[k] + suggested)/2 : suggested
  end
  return all(i -> b[i] < b[i-1],2:length(b)) ? Tuple(b) : powers
end

# The mean log acceptance ratio before truncation is -J. At equilibrium
# J is the sum of the two directed KL divergences. Its square root
# approximates distance along the sequence power path for close levels.
function _power_distances(powers, means)
  result = Union{Missing,Float64}[]
  for i in 1:(length(powers)-1)
    j = (powers[i] - powers[i+1])*(means[i] - means[i+1])
    push!(result, isfinite(j) && j >= 0 ? sqrt(j) : missing)
  end
  return result
end

function _adjust_powers(spacing, powers, attempts, accepted, distance)
  length(powers) > 2 || return powers, :fixed
  if spacing === :distance || (spacing === :auto && any(iszero,accepted))
    # A short pilot can reverse the order of two means. A gap with
    # no exchanges needs positive evidence of separation before we
    # can use this rule. Otherwise keep the protection of the counts.
    cost = coalesce.(distance,0.)
    if maximum(cost) > 0 && all(i -> accepted[i] > 0 || cost[i] > 0,eachindex(cost))
      return _redistribute_powers(powers,cost ./ maximum(cost),false), :distance
    end
  end
  return _space_powers(powers,attempts,accepted), :swaps
end

# Only the measured sweeps should set the spacing. Keep the current
# states, random streams and exchange parity from the warmup.
function _start_measurement!(s::_ExchangeStats)
  s.measurements = 0
  fill!(s.mean,0.)
  fill!(s.m2,0.)
  fill!(s.attempts,0)
  fill!(s.accepted,0)
  fill!(s.changed,0)
end

"""
    tune_tempering([rng,] fit, [plan]; powers=(1,0.5,0.2,0), swap_every=5,
                   warmup=50, sweeps=200, passes=2, spacing=:auto, distributed=false)

Run short private [`TemperedMCMC`](@ref) pilots from the supplied starts.
Keep the number of levels and both endpoints fixed. The last pass
measures the returned `powers`. Use these in a fresh run for production.
`exchanges` reports pooled counts after each pilot warmup. `seeds`
gives the independent repeat seeds.

With `spacing=:auto`, use the observed exchange rates unless a gap
had no accepted exchanges. In that case estimate how far apart the
levels are from their mean sequence log likelihoods and redistribute
the powers by distance. The `distance` column gives the square root of
the estimated mean penalty on the log scale for exchanging neighbours.
An inverted order of the means gives `missing` and contributes zero.
If a gap without exchanges has no positive distance estimate, or all
distances vanish, use exchange rates. Use `:swaps` for rates alone or
`:distance` to try the distance rule even when every gap saw exchanges.
`adjustment` identifies the rule used after each pass. With just two
levels the endpoints are fixed. The last pass only measures them.

Allow at least two passes and enough sweeps to attempt every exchange.
Each pass starts from the input chains again. The pilot leaves the fit,
its draws and the move schedule unchanged. Check the final gap counts,
actual changes and round trips in longer runs. Even frequent exchanges
can leave all chains in one explanation of the outbreak.
"""
function tune_tempering(rng::AbstractRNG, fit::MCMC, plan::SamplingPlan=sampling_plan(fit);
                        powers=(1,0.5,0.2,0), swap_every::Integer=5,
                        warmup::Integer=50, sweeps::Integer=200, passes::Integer=2,
                        spacing::Symbol=:auto, distributed::Bool=false)
  b = _ladder_powers(powers)
  spacing in (:auto,:swaps,:distance) || throw(ArgumentError("Use :auto, :swaps or :distance for spacing"))
  warmup >= 0 && passes >= 2 || throw(ArgumentError("Use nonnegative warmup and at least two passes"))
  swap_every > 0 && div(sweeps,swap_every) >= (length(b) == 2 ? 1 : 2) ||
    throw(ArgumentError("Each pilot must be long enough to try every exchange"))
  rows = DataFrame(pass=Int[], left=Float64[], right=Float64[], attempts=Int[],
                   accepted=Int[], changed=Int[], rate=Float64[],
                   distance=Union{Missing,Float64}[], adjustment=Symbol[])
  seeds = UInt64[]
  for pass in 1:passes
    push!(seeds,rand(rng,UInt64))
    pilot = TemperedMCMC(MersenneTwister(last(seeds)),fit,plan;powers=b,swap_every=swap_every)
    iterate!(pilot,warmup;save_every=0,distributed=distributed)
    for ladder in pilot.ladders
      _start_measurement!(ladder.stats)
    end
    iterate!(pilot,sweeps;save_every=0,distributed=distributed)
    attempts, accepted, changed = (zeros(Int,length(b)-1) for _ in 1:3)
    means = zeros(length(b))
    for ladder in pilot.ladders
      stats = ladder.stats
      attempts .+= stats.attempts
      accepted .+= stats.accepted
      changed .+= stats.changed
      # Every ladder measures the same number of exchange rounds.
      means .+= stats.mean ./ length(pilot.ladders)
    end
    distance = _power_distances(b,means)
    next, method = pass < passes ? _adjust_powers(spacing,b,attempts,accepted,distance) :
                                  (b,:measure)
    for i in eachindex(attempts)
      push!(rows,(pass,b[i],b[i+1],attempts[i],accepted[i],changed[i],accepted[i]/attempts[i],
                  distance[i],method))
    end
    b = next
  end
  return (powers=b, swap_every=Int(swap_every), plan=plan, exchanges=rows, seeds=seeds)
end
tune_tempering(fit::MCMC, args...; kwargs...) = tune_tempering(_default_rng(),fit,args...;kwargs...)
