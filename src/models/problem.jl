# Records and path restrictions are fixed when comparing rival histories.
# A model supplies the observation law. The sampler never supplies one.
struct Evidence{D,A,C}
  data::D
  hidden::Vector{Int}
  constraints::C
  alignment::A
  fixed_paths::Union{Nothing,History}
end
Evidence(data, hidden, constraints, alignment) =
  Evidence(data, hidden, constraints, alignment, nothing)

function Base.getproperty(e::Evidence,k::Symbol)
  k === :samples && return e.alignment === nothing ? nothing : e.alignment.samples
  return getfield(e,k)
end
Base.propertynames(::Evidence, private::Bool=false) =
  (:data,:hidden,:constraints,:alignment,:samples,:fixed_paths)

# A problem travels to a worker without a chain, its RNG or saved draws.
struct InferenceProblem{M,R,D,P,B,I}
  specification::M
  priors::R
  evidence::D
  parameters::P
  nmax::Int
  substitution_parameters::B
  observation_index::I
  target::GeneticTarget
  analysis_id::UInt128
end

# Copy this identifier with a checkpoint, including across processes.
# A newly specified analysis receives a new identity without consuming
# any of the streams used for simulation or sampling.
function InferenceProblem(model,priors,evidence,parameters,nmax,block,index,target)
  return InferenceProblem(model,priors,evidence,parameters,nmax,block,index,target,
                          rand(RandomDevice(),UInt128))
end

function Base.getproperty(p::InferenceProblem, k::Symbol)
  # Computations receive a bound view. The fitted specification can
  # also be reused with other observations or for new simulations.
  k === :model && return _with_alignment(p.specification,p.evidence.alignment)
  k === :law && return p.specification.observations
  k === :case_reports && return p.constraints isa _BoundConstraints ? p.constraints.reports : nothing
  (k === :data || k === :hidden || k === :constraints) && return getfield(p.evidence, k)
  return getfield(p, k)
end
Base.propertynames(p::InferenceProblem, private::Bool=false) =
  (fieldnames(typeof(p))..., :model, :law, :data, :hidden, :constraints, :case_reports)

function _problem_with(p::InferenceProblem; model=p.specification, priors=p.priors,
                       evidence=p.evidence, parameters=p.parameters, target=p.target)
  return InferenceProblem(_with_alignment(model,nothing), priors, evidence, parameters, p.nmax,
                          p.substitution_parameters, p.observation_index, target, p.analysis_id)
end

logtarget(problem::InferenceProblem, score::HistoryScore) = logtarget(problem.target, score)

function _with_target(problem::InferenceProblem, target::GeneticTarget)
  target === problem.target && return problem
  problem.model isa EpidemicModel{PhyloILM} ||
    throw(ArgumentError("A powered sequence likelihood requires a PhyloILM"))
  return _problem_with(problem; target=target)
end

_with_rate_cache(p::InferenceProblem, caches=_FeatureCaches()) =
  _problem_with(p; model=_with_rate_cache(p.specification,caches))

# A fixed path describes every event of that person, including a known
# absence of events when the list is empty. All other people remain free.
function _fixed_paths(m, hidden, paths)
  paths === nothing && return collect(Int, hidden), nothing
  paths isa AbstractDict || throw(ArgumentError("Map each fixed person to their list of events."))
  roster = eachindex(m.initial)
  people = Int[]
  events = Event[]
  for (person, path) in paths
    person isa Integer && person in roster || throw(ArgumentError("Unknown person $person in fixed_paths"))
    push!(people, person)
    for event in path
      event isa Event && event.individual == person ||
        throw(ArgumentError("Every event in the fixed path of person $person must belong to that person."))
      push!(events, event)
    end
  end
  unknown = setdiff(roster, people)
  (hidden == roster || collect(hidden) == unknown) ||
    throw(ArgumentError("Use fixed_paths alone to identify which people have known histories."))
  isempty(people) && return unknown, nothing
  return unknown, History(m, events)
end

function _matches_fixed(problem, history)
  fixed = problem.evidence.fixed_paths
  fixed === nothing && return true
  for person in eachindex(fixed.initial)
    person in problem.hidden && continue
    expected = events_for(fixed, person)
    actual = events_for(history, person)
    length(expected) == length(actual) || return false
    for (a, b) in zip(expected, actual)
      a.transition === b.transition && a.time == b.time || return false
    end
  end
  return true
end

function _check_fixed_support(evidence)
  fixed = evidence.fixed_paths
  fixed === nothing && return
  for person in eachindex(fixed.initial)
    person in evidence.hidden && continue
    _satisfies(fixed, evidence.constraints, person) ||
      throw(ArgumentError("The fixed path for person $person contradicts the event constraints."))
  end
end
