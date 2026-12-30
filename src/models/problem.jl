# Records and path restrictions are fixed when comparing rival histories.
# A model supplies the observation law. The sampler never supplies one.
struct Evidence{D,A,C}
  data::D
  hidden::Vector{Int}
  constraints::C
  alignment::A
  fixed_paths::Union{Nothing,History}
  event_roster::Union{Nothing,History}
end

function Base.getproperty(e::Evidence,k::Symbol)
  k === :samples && return e.alignment === nothing ? nothing : e.alignment.samples
  return getfield(e,k)
end
Base.propertynames(::Evidence, private::Bool=false) =
  (:data,:hidden,:constraints,:alignment,:samples,:fixed_paths,:event_roster)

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
  # Read the stored fields directly. Recursive property lookup can hide
  # the concrete model and constraint types from the inner loops.
  model, evidence = getfield(p,:specification), getfield(p,:evidence)
  k === :model && return _with_alignment(model,getfield(evidence,:alignment))
  k === :law && return model.observations
  k === :case_reports && return getfield(evidence,:constraints).reports
  (k === :data || k === :hidden || k === :constraints) && return getfield(evidence,k)
  return getfield(p, k)
end
Base.propertynames(p::InferenceProblem, private::Bool=false) =
  (fieldnames(typeof(p))..., :model, :law, :data, :hidden, :constraints, :case_reports)

function _problem_with(p::InferenceProblem; model=p.specification, priors=p.priors,
                       evidence=p.evidence, parameters=p.parameters, target=p.target)
  return InferenceProblem(_with_alignment(model,nothing), priors, evidence, parameters, p.nmax,
                          p.substitution_parameters, p.observation_index, target, p.analysis_id)
end

logtarget(problem::InferenceProblem, score::HistoryScore; target::GeneticTarget=problem.target) =
  logtarget(target, score)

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
function _fixed_paths(m, paths)
  paths === nothing && return collect(eachindex(m.initial)), nothing
  if paths isa History
    _check_history(m, paths)
    return Int[], copy(paths)
  end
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
  isempty(people) && return unknown, nothing
  ties = m.conditioning === :first_event ? :course : :reject
  return unknown, History(m, events; ties)
end

function _matches_fixed(evidence, history)
  fixed = evidence.fixed_paths
  fixed === nothing && return true
  for person in eachindex(fixed.initial)
    person in evidence.hidden && continue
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

function _bind_evidence(m, data, alignment, paths, constraints, event_roster)
  hidden, fixed = _fixed_paths(m, paths)
  rules = _constraints(m, constraints)
  if rules.unordered !== nothing && !issubset(rules.unordered.people, hidden)
    throw(ArgumentError("Leave each person with an unassigned date out of fixed_paths."))
  end
  if event_roster !== nothing
    event_roster isa History || throw(ArgumentError("Supply a History for event_roster"))
    m.conditioning === :first_event && !rules.case_roster ||
      throw(ArgumentError("Use event_roster only for first-event conditioning without a complete case series."))
    _check_history(m,event_roster)
    event_roster = copy(event_roster)
  elseif m.conditioning === :first_event && !isempty(hidden) && !rules.case_roster
    throw(ArgumentError("First-event conditioning requires known event membership. Supply a complete CaseReports series, event_roster or all fixed_paths."))
  end
  evidence = Evidence(data, hidden, rules, alignment, fixed, event_roster)
  _check_fixed_support(evidence)
  if event_roster !== nothing
    _matches_fixed(evidence,event_roster) ||
      throw(ArgumentError("The event roster conflicts with the fixed histories."))
    for w in rules.windows
      _occurrence_event(event_roster,w) === nothing &&
        throw(ArgumentError("The event roster omits a required event for person $(w.individual)."))
    end
    for rule in rules.forbidden
      _occurrence_event(event_roster,rule) === nothing ||
        throw(ArgumentError("The event roster includes a forbidden event for person $(rule.individual)."))
    end
  end
  return evidence
end

function InferenceProblem(m::EpidemicModel{M}, law, data;
              parameters::NamedTuple=NamedTuple(), priors::NamedTuple=NamedTuple(),
              event_roster=nothing, fixed_paths=nothing, nmax::Integer=typemax(Int),
              constraints=EventWindow[], substitution_parameters=(), samples=nothing) where M
  law === nothing && data !== nothing && throw(ArgumentError("Missing observation law"))
  for (channel,records) in _observations(law,data)
    channel isa Union{DelayedReports,VisitSchedule} && records === nothing &&
      throw(ArgumentError("Supply observation records. Use an empty list of reports for observed silence."))
  end
  nmax >= 0 || throw(ArgumentError("nmax must be nonnegative"))
  for (key, prior) in pairs(priors)
    prior isa UnivariateDistribution ||
      throw(ArgumentError("Expected a univariate prior for $key"))
    if !haskey(parameters, key)
      centre = try
        quantile(prior, 0.5)
      catch err
        err isa MethodError || rethrow()
        throw(ArgumentError("Supply a starting value for $key because its prior has no median method"))
      end
      isfinite(centre) && insupport(prior, centre) ||
        throw(ArgumentError("Supply a finite starting value within the prior support for $key"))
      parameters = merge(parameters, NamedTuple{(key,)}((centre,)))
    end
  end
  p = _parameters_from_vector(parameters, priors, _parameter_vector(parameters, priors))
  m = _bind_samples(m,samples)
  alignment = M === PhyloILM ? m.genetics.alignment : nothing
  M === PhyloILM && alignment === nothing &&
    throw(ArgumentError("A genetic fit needs at least one sequence"))
  block = Tuple(substitution_parameters)
  if !isempty(block)
    M === PhyloILM || throw(ArgumentError("Substitution parameters require a PhyloILM"))
    allunique(block) && all(k -> k isa Symbol && haskey(priors, k), block) ||
      throw(ArgumentError("Specify distinct substitution parameters with priors"))
  end
  evidence = _bind_evidence(m, data, alignment, fixed_paths, constraints, event_roster)
  model = _model_with(_with_alignment(m,nothing);observations=law)
  return InferenceProblem(model, priors, evidence, p, Int(nmax),
                             block, _observation_index(law, data), GeneticTarget())
end

function _within_limit(problem, h)
  length(h) <= problem.nmax && return true
  return all(i -> h.offsets[i+1] - h.offsets[i] <= problem.nmax, problem.hidden)
end

# First-event conditioning omits the waiting law of the first jump. It is
# defined for an observed set of jumps, not for comparing event counts.
function _same_marks(a, b)
  a.offsets == b.offsets || return false
  for k in eachindex(a.order)
    a.events[a.order[k]].transition == b.events[b.order[k]].transition || return false
  end
  return true
end

# Membership and fixed dates are properties of the study. The first
# chain and the current state have no special role in this check.
function _matches_evidence(problem, h)
  roster = problem.evidence.event_roster
  return (roster === nothing || _same_marks(roster,h)) && _matches_fixed(problem.evidence,h)
end

function _allowed_path(problem, h)
  return h !== nothing && _within_limit(problem, h) && _matches_evidence(problem,h) &&
         _satisfies(h, problem.constraints)
end
