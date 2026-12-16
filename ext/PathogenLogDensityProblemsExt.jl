module PathogenLogDensityProblemsExt

import LogDensityProblems
using Pathogen: ParameterTarget, _UnconstrainedTarget

const Conditional = Union{ParameterTarget, _UnconstrainedTarget}

LogDensityProblems.dimension(t::Conditional) = length(t)
LogDensityProblems.capabilities(::Type{<:Conditional}) = LogDensityProblems.LogDensityOrder{0}()
LogDensityProblems.logdensity(t::Conditional, x) = t(x)

end
