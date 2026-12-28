# %% markdown
# # How much risk did household members share?
#
# The 1861 Hagelloch measles records contain symptom and rash dates. An SEIR model separates acquisition from symptom onset.
# Household, classroom and distance can each explain a close pair of cases.
# The [study](hagelloch_ilm.jl) uses the first 16 records for the short check. Only the full run uses the entire roster.

# %% code
using Pathogen, DataFrames, Random, CairoMakie
CairoMakie.activate!(type="png")
full = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
sweeps = full ? 10_000 : 100
# The short run checks that the analysis works. Inspect precision before reporting an estimate.
include("hagelloch_ilm.jl")
study = hagelloch_ilm(; family=TNILM, full, sweeps, chains=full ? 4 : 2)
fit = study.fit
posterior_estimates(fit)

# %% markdown
# ## Read the answer
#
# A household coefficient adds to the rate contributed by one infectious household member.
# It is a rate per unit time. A probability also depends on the time spent together and other possible sources.

# %% code
answer = posterior(fit, ParameterValue(:household))
summary(answer)

# %% code | Posterior distribution of the additional household transmission rate.
posteriorplot(answer)

# %% markdown
# ## What to check
#
# Compare the coefficient with classroom exposure. Check the latent period and delay bounds against the original records.
# Restricting the roster removes possible sources. Never report the subset run as an estimate for the whole village.
# See [data sources](../../src/datasets.md) for provenance.
