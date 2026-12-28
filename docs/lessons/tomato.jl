# %% markdown
# # How far did infection travel in the greenhouse?
#
# Hughes and colleagues recorded plant positions and positive inspections. Plants already positive by day 42 are infectious at entry.
# A later first positive locates acquisition within a 14-day interval. The [inspection model](inspections.jl) keeps uninfected plants at risk.
# The short check uses the first 30 plants plus every entry case.

# %% code
using Pathogen, DataFrames, Random, CairoMakie
CairoMakie.activate!(type="png")
full = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
sweeps = full ? 10_000 : 100
# The short run checks that the analysis works. Inspect precision before reporting an estimate.
include("inspections.jl")
study = inspections(; full, sweeps, chains=full ? 4 : 2)
fit = study.fit
posterior_estimates(fit)

# %% markdown
# ## Read the answer
#
# The exponent describes how quickly contact rates fall with distance. At exponent one, doubling distance halves a source’s contribution.
# The distance effect and the overall scale can compensate for one another.

# %% code
answer = posterior(fit, ParameterValue(:exponent))
summary(answer)

# %% code | Estimated distance exponent for contact between greenhouse plants.
posteriorplot(answer)

# %% markdown
# ## What to check
#
# Use the complete greenhouse for inference. Check the joint behaviour of both parameters and the effective sample size.
# The study conditions on entry cases. It cannot tell us when they first became infected. See [data sources](../../src/datasets.md).
