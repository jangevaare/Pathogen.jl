# %% markdown
# # Do matching specimens change the likely source?
#
# Two people have dated specimens. A third person can transmit infection between them without being observed.
# The [sequence analysis](../sis/sequence_visits.jl) keeps each genealogy with its transmission history.

# %% code
using Pathogen, DataFrames, Random, CairoMakie
CairoMakie.activate!(type="png")
full = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
sweeps = full ? 10_000 : 100
# The short run checks that the analysis works. Inspect precision before reporting an estimate.
include("../sis/sequence_visits.jl")
matching = ContactSequences.estimate(:match; particles=full ? 4096 : 48)
fit = matching.run
posterior_estimates(fit)

# %% markdown
# ## Read the answer
#
# Genetic evidence changes the weight of each plausible history. The table gives weighted probabilities.
# Compare the exact intermediary probabilities when the two observed bases agree and when they differ.

# %% code
answer = posterior(fit, InfectedBy(2, 1))
display(summary(answer))
[(data, ContactSequences.exact(data).intermediary) for data in (:one, :match, :different)]

# %% code | Estimated probability that person one infected person two, weighted by the dated sequence evidence.
posteriorplot(answer)

# %% markdown
# ## What to check
#
# A shared base can occur without direct transmission. Check the effective number of surviving ancestral lineages.
# Repeat the particle analysis independently to assess Monte Carlo error.
