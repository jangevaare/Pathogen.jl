# %% markdown
# # Which case came first?
#
# C was infectious at entry. A and B acquired infection on days one and two, but we do not know the order.
# The [four possible histories](attribution.jl) have probabilities 49.5%, 0.5%, 49.5% and 0.5%.

# %% code
using Pathogen, DataFrames, Random, CairoMakie
CairoMakie.activate!(type="png")
full = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
sweeps = full ? 10_000 : 100
# The short run checks that the analysis works. Inspect precision before reporting an estimate.
include("attribution.jl")
study = attribution(; full, sweeps)
fit = study.joint
answer = posterior(fit, InfectedBy(2, 1))
summary(answer)

# %% markdown
# ## Read the answer
#
# A can infect B only if A is first. When A is first, A supplies 99% of the hazard.
# Averaging over the two orders gives 49.5%. Compare the calculation that integrates out the sources with the fit that keeps links.

# %% code
comparison = posterior(study.marginal, InfectedBy(2, 1))
summary(comparison)

# %% code | Probability that A infected B across the two possible orderings.
posteriorplot(answer)

# %% markdown
# ## What to check
#
# Two plausible arrows may form an impossible cycle when combined. Select a whole history before following a chain of infection.
# Check that each chain visits both orders and compare their frequencies.
