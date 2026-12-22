# All accumulated weights stay on the log scale. Remove a common offset
# before any division or exponentiation, including for long alignments.
function _normalize_particles!(logw)
  peak = maximum(logw)
  isfinite(peak) || throw(ArgumentError("Particle weights have no finite mass"))
  logw .-= peak
  shift = log(sum(exp,logw))
  logw .-= shift
  return peak + shift
end

# With normalized old weights w and incremental factors r, the relative
# conditional ESS is E_w[r]^2 / E_w[r^2]. It measures only this update.
# Both moments use w once, even when the last step kept unequal weights.
function _relative_cess(logw, likelihood, step)
  peak = maximum(likelihood)
  a, b = -Inf, -Inf
  for k in eachindex(logw)
    x = step*(likelihood[k]-peak)
    a = _report_logadd(a,logw[k]+x)
    b = _report_logadd(b,logw[k]+2x)
  end
  return min(1.,exp(2a-b))
end

_next_power(logw,likelihood,power,fraction) =
  _choose_power(next -> _relative_cess(logw,likelihood,next-power),power,fraction)

function _choose_power(check,power,fraction)
  check(1.) >= fraction && return 1.
  lo,hi = power,1.
  while true
    mid = lo + (hi-lo)/2
    lo < mid < hi || break
    if check(mid) >= fraction
      lo = mid
    else
      hi = mid
    end
  end
  lo > power || throw(ArgumentError("No representable power increase meets conditional_ess"))
  return lo
end

function _annealing_powers(powers, limit)
  powers === nothing && return nothing
  powers isa Union{Tuple,AbstractVector} && length(powers) >= 2 ||
    throw(ArgumentError("Give increasing sequence powers from zero to one"))
  b = Float64[GeneticTarget(x).power for x in powers]
  first(b) == 0 && last(b) == 1 && all(i -> b[i] > b[i-1],2:length(b)) ||
    throw(ArgumentError("Give strictly increasing powers starting at zero and ending at one"))
  length(b)-1 <= limit || throw(ArgumentError("The power schedule exceeds max_stages"))
  return b
end

# One uniform offset and an evenly spaced grid give each parent its
# expected number of offspring. Never select a zero-mass interval.
function _systematic_indices(rng,weights,n)
  # Accumulate in the same order as the scan. The last grid point can
  # round up to the endpoint, past any trailing zero weights.
  total = foldl(+,weights)
  u = rand(rng)
  ids = Vector{Int}(undef,n)
  j,next = 1,first(weights)
  for k in 1:n
    target = min(prevfloat(total),((k-1+u)/n)*total)
    while j < length(weights) && target >= next
      j += 1
      next += weights[j]
    end
    ids[k] = j
  end
  return ids
end

function _particle_chain(fit::MCMC{DiseaseGraph}, d)
  return _chain(DiseaseGraph,PhyloILM,d,nothing,_ParameterBlocks(); save_initial=false)
end

function _particle_chain(fit::MCMC{S}, d) where S<:DiseaseStateSequence
  h, p = d.history, d.parameters
  terms = zeros(length(h.initial))
  _source_score(_draw_model(fit,h,p),h,p,d.sources,terms)
  return _chain(S,PhyloILM,d,nothing,_course_tuning(terms,p.substitution,false);
                save_initial=false)
end

# MCMC rejuvenation starts from each current particle with fresh
# scratch and fixed proposals. Keep the weight attached to that
# particle. Do not apply a second correction for the changed history.
function _rejuvenate!(rng,fit,particles,schedule,power,sweeps)
  changed = 0
  sweeps == 0 && return changed
  target = GeneticTarget(power)
  for i in eachindex(particles)
    old = particles[i]
    mc = _particle_chain(fit,old)
    _powered_block!(rng,mc,schedule,target,sweeps,0)
    isfinite(sum(mc.current.score)) || error("A rejuvenation move returned an unsupported particle")
    changed += _state_changed(old,mc.current)
    particles[i] = mc.current
  end
  return changed
end

function _check_source_block(block, fit; sampling=false)
  block === nothing || (block isa ResampleSources && block.children !== nothing) ||
    throw(ArgumentError("Choose a named acquisition, a group or :all in source_block=ResampleSources(...)"))
  if block !== nothing
    iszero(block.proposals) || (sampling && length(block.children) == 2) ||
      throw(ArgumentError("Only a pair in annealed_smc can use source proposals. For an exact sum use proposals=0."))
    _check_source_indices(block,length(_roster(fit)))
  end
end

# Hold each particle's dates, parameters and other parents fixed.
# The incremental weight is a ratio of two sums over assignments.
# The power-zero sum includes only genealogies with positive likelihood.
function _particle_tables(block, fit, particles, rng=nothing)
  rows = Union{Nothing,_SourceTable}[]
  for d in particles
    model = _draw_model(fit,d.history,d.parameters)
    push!(rows,_source_table(block,model,d; rng=rng))
  end
  return rows
end

function _integrated_step!(logw,particles,tables,config,stage,power)
  # Keep the candidate set fixed for both powers, including every trial
  # power. For a sampled pair the current assignment is one of the slots.
  old = [t === nothing ? 0. : _source_logmass(t,power) for t in tables]
  peaks = [t === nothing ? d.score.genetic : t.peak for (t,d) in zip(tables,particles)]
  peak = maximum(peaks)
  increments = similar(logw)
  function trial(next)
    for i in eachindex(logw)
      t = tables[i]
      ratio = t === nothing ? 0. : _source_logmass(t,next) - old[i]
      increments[i] = ratio + (next-power)*(peaks[i]-peak)
    end
    return _relative_cess(logw,increments,1.)
  end
  # With sums over assignments this curve need not be monotone.
  # Bisection keeps a feasible lower endpoint, with no optimality claim.
  next = config.powers === nothing ? _choose_power(trial,power,config.conditional_ess) :
                                    config.powers[stage+1]
  fraction = trial(next)
  logw .+= increments
  return next, fraction, _normalize_particles!(logw) + (next-power)*peak
end

# Restore the conditional sources independently in each copy. A
# subsequent MCMC transition can safely read the entire joint state.
function _restore_blocks!(rng,fit,particles,tables,indices,power)
  for i in eachindex(particles)
    block = tables[indices[i]]
    block === nothing && continue
    d = particles[i]
    model = _draw_model(fit,d.history,d.parameters)
    particles[i] = _draw_assignment(rng,block,d,model,power)
  end
end

function _particle_stages()
  return DataFrame(power=Float64[], conditional_ess=Union{Missing,Float64}[],
                   particles=Int[], summed=Int[], ess=Float64[], largest_weight=Float64[],
                   resampled=Bool[], ancestors=Int[], moved=Int[],
                   mean_loglikelihood=Float64[], log_increment=Float64[], pooled=Int[])
end

function _anneal(rng,fit,schedule,particles,logw,ancestors,initial_offset,summed,pooled,config)
  n = config.particles
  stages = _particle_stages()
  power, logz = 0.0, 0.0
  for stage in 0:config.max_stages
    tables = nothing
    if stage == 0
      # Failed proposals have zero mass. Include them in the divisor.
      increment = initial_offset + (_normalize_particles!(logw) - log(n))
      fraction = missing
    elseif config.block !== nothing
      tables = _particle_tables(config.block,fit,particles,rng)
      pooled = count(t -> t !== nothing && t.candidates !== nothing,tables)
      summed = count(t -> t !== nothing,tables) - pooled
      power, fraction, increment = _integrated_step!(logw,particles,tables,config,stage,power)
    else
      likelihood = [d.score.genetic for d in particles]
      next = config.powers === nothing ?
        _next_power(logw,likelihood,power,config.conditional_ess) : config.powers[stage+1]
      step = next - power
      fraction = _relative_cess(logw,likelihood,step)
      offset = maximum(likelihood)
      logw .+= step .* (likelihood .- offset)
      increment = _normalize_particles!(logw) + step*offset
      power = next
    end
    logz += increment
    before = length(particles)
    weights = exp.(logw)
    ess, largest = inv(sum(abs2,weights)), maximum(weights)
    # Keep the final weighted sample to avoid an extra resampling error.
    resample = power < 1 && ess < config.resample_threshold*n
    idx = resample ? _systematic_indices(rng,weights,n) : eachindex(particles)
    if resample
      particles = [_snapshot(particles[j]) for j in idx]
      ancestors = ancestors[idx]
      logw = fill(-log(n),n)
      weights = fill(1/n,n)
    end
    tables === nothing || _restore_blocks!(rng,fit,particles,tables,idx,power)
    moved = _rejuvenate!(rng,fit,particles,schedule,power,config.sweeps)
    average = sum(weights[j]*particles[j].score.genetic for j in eachindex(weights))
    push!(stages,(power,fraction,before,summed,ess,largest,resample,length(unique(ancestors)),
                  moved,average,increment,pooled))
    power == 1 && return (particles,weights,logw,ancestors,stages,logz)
  end
  throw(ArgumentError("Reached max_stages at power $power. Check weight collapse, increase the limit or lower conditional_ess."))
end

"""
    ParticleFit

Weighted posterior histories from [`annealed_smc`](@ref). `weights[i]`
belongs to `draws[i]`. `ancestors[i]` identifies the initial proposal
that produced this lineage. Read `stages` to check for concentration and
loss of diversity. `particles`, `ess` and `largest_weight` are measured
before resampling. `summed` counts particles using every possible parent
assignment in a group. `pooled` counts those using sampled parent pairs.
`ancestors` counts retained initial lineages and
`moved` counts particles changed by rejuvenation at that power.

Use [`posterior_estimates`](@ref) or [`particle_estimate`](@ref) for
weighted summaries. `rand(rng, result)` samples one complete state.
Treat stored draws as read-only. Particles can be closely related.
Repeat the entire analysis independently to assess Monte Carlo error.
"""
struct ParticleFit{F,P,D}
  fit::F
  plan::P
  proposals::Int
  draws::Vector{D}
  weights::Vector{Float64}
  logweights::Vector{Float64}
  ancestors::Vector{Int}
  stages::DataFrame
  log_normalizer::Float64
end

function Base.show(io::IO, result::ParticleFit)
  print(io,length(result.draws)," weighted particles from ",result.proposals,
        " proposals at ",nrow(result.stages)," sequence powers, ",
        last(result.stages.ancestors)," retained initial lineages")
end

function Random.rand(rng::AbstractRNG, result::ParticleFit)
  i = first(_systematic_indices(rng,result.weights,1))
  return _snapshot(result.draws[i])
end
Random.rand(result::ParticleFit) = rand(_default_rng(),result)

"""
    annealed_smc([rng,] fit, [plan]; particles=128, sweeps=1, powers=nothing,
                 conditional_ess=0.8, resample_threshold=0.5, max_stages=128,
                 history=nothing, proposal=nothing, source_mix=0.0, source_block=nothing)

Fit a PhyloILM with sequential Monte Carlo. Draw parameters from their
priors. Weight proposed histories, then increase the weight of sequence
evidence from zero to one. All powers require finite genetic support.
Supply increasing `powers` including both endpoints or choose the next
power automatically using the relative conditional effective sample
size (`conditional_ess`). Below `resample_threshold * particles` effective
particles, systematically resample before the next MCMC updates.
Keep the final weighted sample. Use the fixed schedule from a
[`sampling_plan`](@ref) for `sweeps` transitions per particle at each
power, including both endpoints. Set `sweeps=0` to omit these transitions.

A fit need not be started. For a graph with fixed people, provide their
paths in `history`. For legacy graph conditioning include all event marks.
If omitted these inputs come from the first chain. Estimated parameters
and uncertain dates are always proposed afresh. Graph proposals draw
required [`EventWindow`](@ref) dates, then simulate all remaining exits
between them. In place of this proposal, a graph callback
`proposal(rng,problem,parameters,reference)` receives the same input
history, possibly `nothing`. Treat it as read-only. The callback returns
`(history=h, logdensity=logq)` or `nothing` for a failed draw. It must
cover the target and include every random choice in the normalized
density of the returned path, integrating out any auxiliary choices.
One-pass fits use their reports and finite nonnegative delay bounds.

For each acquisition the initial parent proposal mixes the normalized
epidemic source probabilities (including any network prior) with weight
`source_mix` on a uniform draw among supported origins. The importance
weights correct for this choice. Zero-weight proposals count towards
the initial sample size. If every proposal fails, the run raises an error.

Use `source_block=ResampleSources((i,j))` to sum over the parents of
two cases, or `ResampleSources(:all)` for a small network. At each stage
weight by a ratio of sums over assignments and restore the conditional
parents before any MCMC moves. Missing episodes or a product of source
counts above the block's `max_assignments` use the ordinary weight for
that particle. Check `summed` in the stage table. Choosing the block
using a pilot requires a separate run and a fixed choice here.

For many infectious contacts, `source_block=ResampleSources((i,j); proposals=k)`
uses at most `k+1` slots per table. Initialization scores the proposed
history first. When more assignments are possible, it then replaces
both parents using a table of independent proposals.
Each later table keeps the current pair alongside `k` proposals. The
update compares both powers on the same table, correcting for the
proposal probability and retaining duplicates. Check `stages.pooled`.
A small table can miss important pairs. Repeat with more proposals
and compare to full sums where possible.

Returns a [`ParticleFit`](@ref). Its `log_normalizer` estimates the log
integral in the model's chosen time units and conditioning convention.
Hard bounds can omit constants, fixed dates are conditioned upon, and
adaptive powers can introduce bias. Avoid using this as a Bayes factor
without specifying compatible normalized models and checking precision.
"""
function annealed_smc(rng::AbstractRNG, fit::MCMC{S,M}, plan::SamplingPlan=sampling_plan(fit);
                      particles::Integer=128, sweeps::Integer=1, powers=nothing,
                      conditional_ess::Real=0.8, resample_threshold::Real=0.5,
                      max_stages::Integer=128, history=nothing, proposal=nothing,
                      source_mix::Real=0., source_block=nothing) where {S,M}
  M === PhyloILM || throw(ArgumentError("Annealing sequence evidence requires a PhyloILM"))
  particles > 0 && max_stages > 0 && sweeps >= 0 ||
    throw(ArgumentError("Use positive particles and max_stages and nonnegative sweeps"))
  0 < conditional_ess < 1 && 0 <= resample_threshold <= 1 && 0 <= source_mix <= 1 ||
    throw(ArgumentError("Use fractions in [0,1], and conditional_ess strictly between zero and one"))
  S === DiseaseGraph || proposal === nothing ||
    throw(ArgumentError("A custom path proposal needs a graph fit"))
  _check_source_block(source_block,fit; sampling=true)
  settings = (particles=Int(particles), sweeps=Int(sweeps), max_stages=Int(max_stages), block=source_block,
              powers=_annealing_powers(powers,max_stages), conditional_ess=Float64(conditional_ess),
              resample_threshold=Float64(resample_threshold))
  reference = _particle_template(fit,history)
  model, private = _private_plan(fit,plan)
  schedule = _powered_schedule(model,private)
  initial = _initial_particles(rng,model,reference,proposal,Float64(source_mix),settings.particles,source_block)
  result = _anneal(rng,model,schedule,initial...,settings)
  return ParticleFit(model,private,settings.particles,result...)
end

annealed_smc(fit::MCMC, plan::SamplingPlan=sampling_plan(fit); kwargs...) =
  annealed_smc(_default_rng(),fit,plan;kwargs...)

"""
    particle_estimate(f, result::ParticleFit; source_block=nothing)

Average a number or indicator computed on each complete particle.
Return `missing` from `f` when the question does not apply. `occurrence`
is the total weight of particles for which the question is defined.
`log_occurrence` preserves very small probabilities on the log scale.
`estimate` conditions on those particles. `effective_particles`
measures weight concentration. `effective_lineages` first pools the
weight of particles descended from the same initial proposal. Neither
quantity is a count of independent posterior draws.

To average over a small group of possible parents within each particle,
set `source_block=ResampleSources((i,j))` or `ResampleSources(:all)`.
A missing group or an oversized table uses the retained assignment.
This summary needs an exact group (`proposals=0`), even when the fit
used sampled pairs during weighting.
"""
function particle_estimate(f, result::ParticleFit; source_block=nothing)
  source_block === nothing && return _particle_average([f(d) for d in result.draws], result)
  _check_source_block(source_block,result.fit)
  answers = [_source_average(f,result.fit,d,source_block) for d in result.draws]
  return _particle_average(first.(answers),result,last.(answers) .+ result.logweights)
end

# Pool conditional mass within the particle before measuring its
# contribution to ESS. Alternative assignments are not new particles.
function _source_average(f,fit,d,block)
  m = _draw_model(fit,d.history,d.parameters)
  table = _source_table(block,m,d)
  table === nothing && return (f(d),0.)
  logs = [_row_logweight(table,1.,i) for i in eachindex(table.logprob)]
  logs .-= _source_logmass(table,1.)
  values = [logs[i] == -Inf ? missing : f(_assignment(table,i,d,m)) for i in eachindex(logs)]
  value, mass = _conditional_average(values,logs)
  return value, mass
end

# A rare conditioning event can have a finite log probability below
# log(floatmin(Float64)). Center *after* dropping undefined answers.
function _conditional_average(values,logs)
  weights = [ismissing(x) ? -Inf : w for (x,w) in zip(values,logs)]
  used = count(isfinite,weights)
  used == 0 && return (missing,-Inf,0,weights)
  logmass = _normalize_particles!(weights)
  weights .= exp.(weights)
  mass, mean = 0., 0.
  for (x,w) in zip(values,weights)
    iszero(w) && continue
    isfinite(x) || throw(ArgumentError("Return a finite number or missing for each particle"))
    delta, step = x - mean, w/(w+mass)
    mean = isfinite(delta) ? mean + step*delta : (mass/(mass+w))*mean + step*x
    mass += w
  end
  return mean, min(0.,logmass), used, weights
end

function _particle_average(values,result,logs=result.logweights)
  mean, logmass, used, weights = _conditional_average(values,logs)
  particles, families = 0., 0.
  if used > 0
    lineages = zeros(result.proposals)
    for (w,label) in zip(weights,result.ancestors)
      lineages[label] += w
    end
    particles, families = inv(sum(abs2,weights)), inv(sum(abs2,lineages))
  end
  return (estimate=mean, occurrence=exp(logmass), log_occurrence=logmass, used=used,
          effective_particles=particles, effective_lineages=families)
end

"""
    posterior_estimates(result::ParticleFit, [plan=result.plan])

Use the stored questions or create a new plan with
`sampling_plan(result.fit, questions...)`. A one-pass result has a
private copy of the model settings. Source,
date and order estimates condition on the required episodes existing.
See [`particle_estimate`](@ref) for arbitrary functions of a history.
"""
function posterior_estimates(result::ParticleFit, plan::SamplingPlan=result.plan)
  _check_plan(result.fit,plan)
  isempty(plan.questions) && throw(ArgumentError("Include questions in your sampling plan"))
  reader = _answer_reader(result.fit,plan.questions,plan.estimators)
  answers = [copy(reader(d)) for d in result.draws]
  rows = DataFrame(question=String[],estimator=Symbol[],estimate=Union{Missing,Float64}[],
                   occurrence=Float64[],log_occurrence=Float64[],used=Int[],
                   effective_particles=Float64[],effective_lineages=Float64[])
  for j in eachindex(plan.questions)
    stats = _particle_average([a[j] for a in answers], result)
    push!(rows,(_question_label(plan.questions[j]),plan.estimators[j],values(stats)...))
  end
  return rows
end
