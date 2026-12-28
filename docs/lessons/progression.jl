# %% markdown
# # Which illnesses reach the reporting system?
#
# A severe illness is more likely to be recorded. Delays can put a report outside the period under surveillance.
# The [reporting model](severity_reports.jl) follows 20 people, including four without surveillance.

# %% code
using Pathogen, DataFrames, Random, CairoMakie
CairoMakie.activate!(type="png")
full = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
sweeps = full ? 10_000 : 100
# The short run checks that the analysis works. Inspect precision before reporting an estimate.
include("severity_reports.jl")
analysis = severity_reports(; sweeps)
fit = analysis.uncertain
length(analysis.reports)

# %% markdown
# ## Read the answer
#
# The first fit assumes known detection probabilities. The second estimates the probability that a severe illness is detected.
# Keep a person with no reports in the population. Their history can still affect other people.

# %% code
answer = posterior(fit, ParameterValue(:severe))
summary(answer)

# %% code | Estimated probability that a severe illness is detected.
posteriorplot(answer)

# %% markdown
# ## What to check
#
# Compare uncertainty in detection with uncertainty in the number of severe illnesses.
# A short run can miss combinations of many illnesses and low detection. The simulation settings give a check on interpretation.
