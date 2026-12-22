function _stored_plan(fit::MCMC)
  fit.plan === nothing && throw(ArgumentError("Pass a question or sampling plan to summarize this fit"))
  return fit.plan
end

function _question_spec(fit::MCMC,plan::SamplingPlan,parameters=nothing)
  _check_plan(fit,plan)
  isempty(plan.questions) && throw(ArgumentError("Select at least one question"))
  return plan.questions,plan.estimators
end

_question_spec(fit::MCMC,q::InferenceQuestion,parameters=nothing) = _question_spec(fit,(q,),parameters)
function _question_spec(fit::MCMC,request::Union{Tuple,AbstractVector},parameters=nothing)
  isempty(request) && throw(ArgumentError("Select at least one question"))
  all(q -> q isa InferenceQuestion,request) || throw(ArgumentError("Supply epidemiological questions"))
  questions = InferenceQuestion[request...]
  return questions,Symbol[_estimator(fit,q;parameters=parameters) for q in questions]
end

# The private particle fit has no chains. Use a saved state's parameter
# names, including those of concrete one-pass substitution models.
_question_spec(result::ParticleFit,request) =
  _question_spec(result.fit,request,first(result.draws).parameters)

"""
    question_draws(fit, [questions]; burnin=1, thin=1)
    question_draws(result::Union{TemperedMCMC,ParticleFit}, [questions])

Return one row per question and saved state. Supply a question, a tuple
or vector of questions, or a [`sampling_plan`](@ref). For a fit from `infer`, omitting the questions selects its saved plan. A tempered run
defaults to the stored plan and reads only the cold chains. `chain` and
`sweep` identify chain draws. `burnin` and `thin` select retained draws
within each chain, including for a tempered run.

A particle result defaults to the stored plan. `particle` and `ancestor`
identify the particle and its initial lineage. `weight` and `logweight`
give its normalized weight, repeated for each question. Group by `index`
when working with weights. Missing values indicate an undefined answer
in that draw, including zero-mass particles. Keep missing rows to
estimate the probability that the question is defined.
"""
function question_draws(fit::MCMC,request=_stored_plan(fit);burnin::Integer=1,thin::Integer=1)
  questions,estimators = _question_spec(fit,request)
  chain,sweep,index = Int[],Int[],Int[]
  values = Union{Missing,Float64}[]
  answers = _answer_reader(fit,questions,estimators)
  for (c,s,d) in _retained(fit,burnin,thin)
    for (j,value) in enumerate(answers(d))
      push!(chain,c)
      push!(sweep,s)
      push!(index,j)
      push!(values,value)
    end
  end
  return _question_frame(questions,estimators,chain,sweep,index,values)
end

question_draws(result::TemperedMCMC,request=result.plan;kwargs...) =
  question_draws(result.cold,request;kwargs...)

function _particle_question_values(result,questions,estimators)
  answers = _answer_reader(result.fit,questions,estimators)
  values = fill!(Matrix{Union{Missing,Float64}}(undef,length(questions),length(result.draws)),missing)
  for (i,d) in enumerate(result.draws)
    result.logweights[i] == -Inf && continue
    values[:,i] .= answers(d)
  end
  return values
end

function question_draws(result::ParticleFit,request=result.plan)
  questions,estimators = _question_spec(result,request)
  values = _particle_question_values(result,questions,estimators)
  index = repeat(axes(values,1);outer=size(values,2))
  particle = repeat(axes(values,2);inner=size(values,1))
  labels = map(_question_label,questions)
  return DataFrame(particle=particle,ancestor=result.ancestors[particle],index=index,
                   question=labels[index],estimator=estimators[index],value=vec(values),
                   weight=result.weights[particle],logweight=result.logweights[particle])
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
function posterior_estimates(fit::MCMC,request=_stored_plan(fit);burnin::Integer=1,thin::Integer=1)
  questions,estimators = _question_spec(fit,request)
  n = length(questions)
  means = zeros(n)
  counts = zeros(Int,n)
  changed = falses(n)
  ndraws = 0
  answers = _answer_reader(fit,questions,estimators)
  for (_,_,d) in _retained(fit,burnin,thin)
    ndraws += 1
    for (j,x) in enumerate(answers(d))
      ismissing(x) && continue
      changed[j] |= counts[j] > 0 && x != means[j]
      counts[j] += 1
      delta = x - means[j]
      means[j] += isfinite(delta) ? delta/counts[j] : x/counts[j] - means[j]/counts[j]
    end
  end
  estimates = Union{Missing,Float64}[counts[j]==0 ? missing : means[j] for j in 1:n]
  status = [counts[j]==0 ? :absent : changed[j] ? :varied : :constant for j in 1:n]
  return DataFrame(question=map(_question_label,questions),estimator=copy(estimators),
                   estimate=estimates,occurrence=counts ./ ndraws,used=counts,
                   draws=fill(ndraws,n),trace=status)
end

posterior_estimates(result::TemperedMCMC,request=result.plan;kwargs...) =
  posterior_estimates(result.cold,request;kwargs...)

function posterior_estimates(result::ParticleFit,request=result.plan)
  questions,estimators = _question_spec(result,request)
  answers = _particle_question_values(result,questions,estimators)
  rows = DataFrame(question=String[],estimator=Symbol[],estimate=Union{Missing,Float64}[],
                   occurrence=Float64[],log_occurrence=Float64[],used=Int[],
                   effective_particles=Float64[],effective_lineages=Float64[])
  for j in axes(answers,1)
    values = view(answers,j,:)
    stats = _particle_average(values,result)
    push!(rows,(_question_label(questions[j]),estimators[j],Base.values(stats)...))
  end
  return rows
end
