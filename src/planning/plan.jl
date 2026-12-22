# Plans bind a reusable sweep and estimators to a particular analysis.
# Neither the schedule nor the plan owns any adaptation state or draws.
struct SamplingPlan{P,S,A}
  problem::P
  strategy::Symbol
  schedule::S
  questions::Vector{InferenceQuestion}
  estimators::Vector{Symbol}
  notes::Vector{String}
  assessment::A
end
