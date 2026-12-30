function _stored_plan(fit::MCMC)
  fit.plan === nothing && throw(ArgumentError("Pass a question or sampling plan to summarize this fit"))
  return fit.plan
end

_stored_plan(result::Union{TemperedMCMC,ParticleFit}) = result.plan

function _question_spec(source,plan::SamplingPlan)
  _check_plan(_analysis_fit(source),plan)
  isempty(plan.questions) && throw(ArgumentError("Select at least one question"))
  return plan.questions,plan.estimators
end

# Keep the pilot's decision for the original request, including its time
# and episode. A new question gets a fresh choice. An explicit estimator
# always requests that method, even after a fit selected another one.
_same_question(a,b) = typeof(a) === typeof(b) &&
  all(name -> isequal(getfield(a,name),getfield(b,name)),fieldnames(typeof(a)))

_question_spec(source,q::InferenceQuestion) = _question_spec(source,(q,))
function _question_spec(source,request::Union{Tuple,AbstractVector})
  isempty(request) && throw(ArgumentError("Select at least one question"))
  all(q -> q isa InferenceQuestion,request) || throw(ArgumentError("Supply epidemiological questions"))
  questions = InferenceQuestion[request...]
  fit, plan = _analysis_fit(source), source.plan
  if !isnothing(plan)
    _check_plan(fit,plan)
    if length(questions) == length(plan.questions) && all(_same_question.(questions,plan.questions))
      return questions,plan.estimators
    end
  end
  methods = map(questions) do q
    if !isnothing(plan) && _requested_estimator(q) === :auto
      matches = findall(other -> _same_question(q,other),plan.questions)
      if !isempty(matches)
        choices = plan.estimators[matches]
        allequal(choices) || throw(ArgumentError(
          "This question has several estimators in the plan. Supply the whole plan or choose one explicitly."))
        return first(choices)
      end
    end
    return _estimator(fit,q)
  end
  return questions,methods
end

"""
    question_draws(fit, [questions]; burnin=1, thin=1)
    question_draws(result::Union{TemperedMCMC,ParticleFit}, [questions])

Return one row per question and saved state. Supply a question, a tuple
or vector of questions, or a [`sampling_plan`](@ref). For a fit from `infer`, omitting the questions selects its saved plan. A tempered run
defaults to the stored plan and reads only the cold chains. A question
repeated with `:auto` keeps its planned estimator. If identical requests
had different estimators, supply the whole plan or choose one explicitly.
New questions use the methods available for the fitted model. `chain` and
`sweep` identify chain draws. `burnin` and `thin` select retained draws
within each chain, including for a tempered run.

A particle result defaults to the stored plan. `particle` and `ancestor`
identify the particle and its initial lineage. `weight` and `logweight`
give its normalized weight, repeated for each question. Group by `index`
when working with weights. Missing values indicate an undefined answer
in that draw, including zero-mass particles. Keep missing rows to
estimate the probability that the question is defined.
"""
function question_draws(source::Union{MCMC,TemperedMCMC},request=_stored_plan(source);
                        burnin::Integer=1,thin::Integer=1)
  fit = _analysis_fit(source)
  questions,estimators = _question_spec(source,request)
  chain,sweep,index = Int[],Int[],Int[]
  values = Union{Missing,Float64}[]
  answers = _answer_reader(fit,questions,estimators)
  _each_answer(_retained(fit,burnin,thin),answers) do _,c,s,row
    for (j,value) in enumerate(row)
      push!(chain,c)
      push!(sweep,s)
      push!(index,j)
      push!(values,value)
    end
  end
  return _question_frame(questions,estimators,chain,sweep,index,values)
end

function _particle_question_values(result,questions,estimators,mixtures=nothing)
  answers = _answer_reader(result.fit,questions,estimators;mixtures)
  values = fill!(Matrix{Union{Missing,Float64}}(undef,length(questions),length(result.draws)),missing)
  for (i,d) in enumerate(result.draws)
    result.logweights[i] == -Inf && continue
    values[:,i] .= answers(d,nothing,result.logweights[i])
  end
  return values
end

function question_draws(result::ParticleFit,request=result.plan)
  questions,estimators = _question_spec(result,request)
  values = _particle_question_values(result,questions,estimators)
  index = repeat(axes(values,1);outer=size(values,2))
  particle = repeat(axes(values,2);inner=size(values,1))
  labels = map(_question_label,questions)
  weights, logs = _particle_weights(result)
  return DataFrame(particle=particle,ancestor=result.ancestors[particle],index=index,
                   question=labels[index],estimator=estimators[index],value=vec(values),
                   weight=weights[particle],logweight=logs[particle])
end

# Report the weights for the whole population. Keep finite log weights
# even when their ordinary weights round to zero. Every question separately
# centers the original log weights on its own eligible set.
function _particle_weights(result)
  logs = copy(result.logweights)
  _normalize_particles!(logs)
  normalized = exp.(logs)
  weights = all(isapprox.(result.weights,normalized)) ? copy(result.weights) : normalized
  return weights, logs
end

# Only the pooled estimate, each chain and its batches need running moments.
# The amount of storage for a summary is independent of the number of sweeps.
mutable struct _AnswerMoments
  draws::Int
  used::Int
  average::Float64
  scatter::Float64
  varied::Bool
end
_AnswerMoments() = _AnswerMoments(0,0,0.,0.,false)

function _add_answer!(moments, value)
  moments.draws += 1
  ismissing(value) && return
  difference = value - moments.average
  moments.varied |= moments.used > 0 && !iszero(difference)
  moments.used += 1
  count = moments.used
  moments.average += isfinite(difference) ? difference/count :
                     value/count - moments.average/count
  moments.scatter += difference * (value - moments.average)
end

function _answer_clock(fit,burnin,thin)
  clocks = [view(chain.saved_sweeps,1+burnin:thin:length(chain.draws)) for chain in fit.markov_chains]
  clock = first(clocks)
  spacing = length(clock) > 1 ? clock[2] - clock[1] : 1
  regular = spacing > 0 && all(==(clock),clocks) &&
            all(i -> clock[i]-clock[i-1] == spacing,2:length(clock))
  n = length(clock)
  return (; regular, n, chains=length(clocks), batches=min(8,n))
end

function _answer_accumulator(clock)
  return (total=_AnswerMoments(),
          chains=[_AnswerMoments() for _ in 1:clock.chains],
          batches=[_AnswerMoments() for _ in 1:clock.batches, _ in 1:clock.chains],
          halves=[_AnswerMoments() for _ in 1:2, _ in 1:clock.chains])
end

function _accumulate_answer!(stats,clock,chain,value)
  _add_answer!(stats.total,value)
  _add_answer!(stats.chains[chain],value)
  clock.regular || return
  row = stats.chains[chain].draws
  batch = cld(row*clock.batches,clock.n)
  _add_answer!(stats.batches[batch,chain],value)
  # For odd lengths omit only the middle draw from the split-chain check.
  half = div(clock.n,2)
  row <= half && _add_answer!(stats.halves[1,chain],value)
  row > clock.n-half && _add_answer!(stats.halves[2,chain],value)
end

# Estimate the variance of a pooled mean from non-overlapping batches.
# The second calculation treats entire independent chains as batches. Retain
# the more conservative of the two errors if the chains disagree.
function _mean_variance(residual,stats)
  variance(groups) = sum(group -> residual(group)^2/group.draws,groups) /
                     ((length(groups)-1)*stats.total.draws)
  within = variance(stats.batches)
  return length(stats.chains) == 1 ? within : max(within,variance(stats.chains))
end

# The unranked split R-hat here compares means on the original numerical
# scale. A constant trace has no within-chain scale for this calculation.
function _split_check(halves,center)
  size(halves,2) >= 2 || return missing
  n = first(halves).draws
  offsets = map(group -> (group.average-center)*group.used/n, halves)
  within = mean(halves) do group
    gaps = n-group.used
    extra = gaps == 0 ? 0.0 : (group.average-center)^2*(group.used/n)*gaps
    (group.scatter + extra)/(n-1)
  end
  between = var(offsets)
  iszero(within) && return iszero(between) ? missing : Inf
  return sqrt((n-1)/n + between/within)
end

function _answer_precision(fit,q,method,stats,clock)
  total = stats.total
  occurrence = total.used/total.draws
  known = occurrence == 1 && _known_denominator(fit,q)
  occurrence_mcse = known ? 0.0 : missing
  unavailable(reason) = (; mcse=missing, occurrence_mcse, effective_samples=missing,
                            rhat=missing, diagnostic=reason)
  total.used == 0 && return unavailable("No retained history has a defined answer.")
  if !clock.regular
    return unavailable("Use matching, regularly spaced saved sweeps for chain diagnostics.")
  end
  if clock.n >= 16 && occurrence < 1
    presence = _mean_variance(group -> group.used - group.draws*occurrence,stats)
    presence > 0 && (occurrence_mcse = sqrt(presence))
  end
  if !total.varied && _known_constant(fit,q,method)
    return (; mcse=0.0, occurrence_mcse, effective_samples=missing, rhat=missing,
            diagnostic="The inputs determine the answer. A constant has no scale for a chain comparison.")
  end
  clock.n >= 16 || return unavailable("Keep at least 16 saved draws per chain to estimate precision.")
  rhat = _split_check(stats.halves,total.average)
  if any(chain -> !chain.varied, stats.chains)
    return merge(unavailable("A chain has no variation among its defined answers."),(; rhat))
  end
  if any(column -> count(group -> group.used > 0,column) < 2,eachcol(stats.batches))
    return merge(unavailable("The conditioning event occurred in too few batches."),(; rhat))
  end
  # The ratio influence is zero on missing sweeps. Removing such sweeps
  # before batching would silently change the time between observations.
  variance = _mean_variance(stats) do group
    group.used*(group.average-total.average)/occurrence
  end
  isfinite(variance) && variance > 0 || return merge(
    unavailable("The batch means cannot resolve the simulation error."),(; rhat))
  effective_samples = total.scatter / ((total.draws-1)*occurrence^2*variance)
  diagnostic = ismissing(occurrence_mcse) ? "Occurrence uncertainty is unresolved." :
               ismissing(rhat) ? "Use multiple chains to compare their means." :
               rhat > 1.01 ? "The split-chain means differ. Inspect the traces." : nothing
  return (; mcse=sqrt(variance), occurrence_mcse, effective_samples, rhat, diagnostic)
end

function _joint_probability(q,estimate,occurrence)
  _question_outcome(q) === :binary || return missing
  return ismissing(estimate) ? 0.0 : estimate*occurrence
end

function _chain_summary(fit,q,method,stats,clock)
  total = stats.total
  estimate = total.used == 0 ? missing : total.average
  occurrence = total.used/total.draws
  trace = total.used == 0 ? :absent : total.varied ? :varied : :constant
  precision = _answer_precision(fit,q,method,stats,clock)
  joint = _joint_probability(q,estimate,occurrence)
  return (; estimate, occurrence, log_occurrence=log(occurrence), used=total.used,
          log_joint_probability=log(joint),
          draws=total.draws, trace, joint_probability=joint,
          precision..., effective_particles=missing, effective_lineages=missing)
end

function _particle_summary(result,q,values,logs,conditional=nothing)
  stats = _particle_average(values,result;conditional)
  diagnostic = ismissing(stats.estimate) ? "No particle with positive weight has a defined answer." :
               "Repeat the particle analysis independently to estimate simulation error."
  # The episode can be common even when the only matching source has
  # weight below the floating-point range. Sum successes on the log scale.
  log_joint_probability = if _question_outcome(q) === :binary
    mass = -Inf
    for (value,logweight) in zip(values,logs)
      if !ismissing(value) && value > 0
        mass = _report_logadd(mass,logweight + log(value))
      end
    end
    min(0.,mass)
  else
    missing
  end
  return (; stats..., draws=length(values), trace=:particles, log_joint_probability,
          joint_probability=_joint_probability(q,stats.estimate,stats.occurrence),
          mcse=missing, occurrence_mcse=missing, effective_samples=missing, rhat=missing, diagnostic)
end

"""
    posterior_estimates(fit, [questions]; burnin=1, thin=1)
    posterior_estimates(result::Union{TemperedMCMC,ParticleFit}, [questions])

Average the answers to [`question_draws`](@ref) over states where each
question is defined. `occurrence` is the fraction of retained chain draws
or the total particle weight with a defined answer. The conditional
estimate is missing when that mass is zero. `used` counts the retained
draws with defined answers, restricted to positive-mass particles for a
particle result. For particles `log_occurrence` preserves very small
probabilities, and `effective_particles` and `effective_lineages`
describe concentration within the conditioning event.
These are weight diagnostics. Compare independent fits for Monte Carlo
error. A flat chain trace can be a known probability, a fixed path or a
warning that a chain is stuck. Inspect traces and agreement across chains.
"""
function posterior_estimates(source::Union{MCMC,TemperedMCMC},request=_stored_plan(source);
                             burnin::Integer=1,thin::Integer=1)
  fit = _analysis_fit(source)
  questions,methods = _question_spec(source,request)
  retained = _retained(fit,burnin,thin)
  clock = _answer_clock(fit,burnin,thin)
  accumulators = [_answer_accumulator(clock) for q in questions]
  answers = _answer_reader(fit,questions,methods)
  _each_answer(retained,answers) do _,chain,_,row
    for (stats,value) in zip(accumulators,row)
      _accumulate_answer!(stats,clock,chain,value)
    end
  end
  rows = map(questions,methods,accumulators) do q,estimator,stats
    (; question=_question_label(q), estimator, _chain_summary(fit,q,estimator,stats,clock)...)
  end
  return DataFrame(rows)
end

function posterior_estimates(result::ParticleFit,request=result.plan)
  questions,methods = _question_spec(result,request)
  answers = _particle_question_values(result,questions,methods)
  _, logs = _particle_weights(result)
  rows = map(questions,methods,eachrow(answers)) do q,estimator,values
    (; question=_question_label(q), estimator, _particle_summary(result,q,values,logs)...)
  end
  return DataFrame(rows)
end

"""
    target_draws(fit; burnin=1, thin=1, target=fit.problem.target)

Read the log posterior (up to an additive constant) and its five raw
contributions on the original sweep clock. The posterior uses the fit's
sequence weight unless you supply another `target`. The `genetic` column
always gives the full sequence log likelihood. Use these values to see
whether a change in fit to the observations accompanies a change in the
epidemic or transmission history. A tempered run contributes only its
cold chains. Values come from each saved state's component record.
To check a proposed history independently, use [`logtarget`](@ref).
"""
function target_draws(fit::MCMC; burnin::Integer=1, thin::Integer=1,
                      target::GeneticTarget=fit.problem.target)
  rows = DataFrame(chain=Int[], sweep=Int[], posterior=Float64[], epidemic=Float64[],
                   source=Float64[], observation=Float64[], genetic=Float64[], prior=Float64[])
  for (chain,sweep,draw) in _retained(fit,burnin,thin)
    terms = draw.components
    push!(rows,(chain,sweep,logtarget(target,terms),terms.epidemic,terms.source,
                terms.observation,terms.genetic,terms.prior))
  end
  return rows
end

target_draws(run::TemperedMCMC; kwargs...) = target_draws(run.cold; kwargs...)
