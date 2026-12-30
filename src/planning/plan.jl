# Plans bind a reusable sweep and estimators to a particular analysis.
# Neither the schedule nor the plan owns any adaptation state or draws.
"""
    SamplingPlan

A checked update schedule and estimators for one analysis. After a pilot,
`starts` contains one complete state per chain. Sampling always copies
these states and starts fresh random streams and adaptation counters.
Inspect `assessment` for the evidence behind a recommendation.
"""
struct SamplingPlan{P,S,A,B}
  problem::P
  strategy::Symbol
  schedule::S
  questions::Vector{InferenceQuestion}
  estimators::Vector{Symbol}
  notes::Vector{String}
  assessment::A
  starts::B
  chains::Union{Int,Nothing}
end

SamplingPlan(problem, strategy, schedule, questions, estimators, notes, assessment) =
  SamplingPlan(problem, strategy, schedule, questions, estimators, notes, assessment, nothing, nothing)

function SamplingPlan(problem,strategy,attempts,moves,options,questions,estimators,notes,frozen)
  schedule = Schedule{typeof(moves)}(moves,attempts,strategy !== :manual,frozen)
  return SamplingPlan(problem,strategy,schedule,questions,estimators,notes,nothing)
end

function Base.getproperty(plan::SamplingPlan,k::Symbol)
  schedule = getfield(plan,:schedule)
  k === :moves && return schedule.moves
  k === :options && return NamedTuple()
  k === :path_attempts && return schedule.path_attempts
  k === :frozen && return schedule.frozen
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
      # Older saved assessments only labelled schedules by strategy.
      labels = map(eachindex(sampler.strategies)) do id
        name = sampler.strategies[id]
        passes = haskey(sampler,:rate_passes) ? sampler.rate_passes[id] : 0
        passes == 1 && return "$name (1 rate pass)"
        passes > 0 ? "$name ($passes rate passes)" : string(name)
      end
      print(io,"\n  Schedules: ",join(labels,", "),
            ". Comparisons: ",sampler.schedule_comparisons," between schedules, ",
            sampler.estimator_comparisons," between estimator sets.")
      if !isempty(sampler.traces)
        print(io,"\n  Estimators tried: ",join(unique(sampler.traces.estimator),", "))
      end
      for row in eachrow(sampler.skipped)
        id = hasproperty(row,:schedule_id) ? row.schedule_id : missing
        label = ismissing(id) ? row.strategy : labels[id]
        print(io,"\n  Excluded ",label,": ",row.reason)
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
