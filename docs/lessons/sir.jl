# %% markdown
# # What can a symptom date tell us about transmission?
#
# One person was infectious at entry. Two others reported infection on days one and two.
# Allow up to half a day between a transition and its report. A removal ends infectiousness.
# The [study](../phylo/slice_risk.jl) estimates contact and recovery rates. The report windows force both sources to be infectious when the third person acquires infection. Each supplies half of the hazard.

# %% code
using Pathogen, DataFrames, Random, CairoMakie
CairoMakie.activate!(type="png")
full = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
sweeps = full ? 10_000 : 100
# The short run checks that the analysis works. Inspect precision before reporting an estimate.
include("../phylo/slice_risk.jl")
problem = sir_problem()
fit = sir_study(problem; full, sweeps)
display(posterior_estimates(fit))
answer = posterior(fit, InfectedBy(3, 2))
summary(answer)

# %% markdown
# ## Read the answer
#
# The probability refers to the third person acquiring infection from the second.
# Compare dates and links within the same saved history. Changing the possible delay changes which links have support.

# %% code
examples = realizations(MersenneTwister(438), fit, answer; n=3)
[(example.key, example.links) for example in examples]

# %% code | Three complete sets of possible sources for the two infections during follow-up.
transmissionplot(examples; columns=1)

# %% markdown
# ## What to check
#
# Inspect the sampler diagnostics and repeat with independent chains before interpreting the point estimate.
# The entry case is an existing episode, so it does not count as an introduction during follow-up.

# %% markdown
# ## Advanced comparison
#
# The external slice sampler changes how the rates are updated. Use the same bound problem so the records, priors and source question stay fixed.

# %% code
alternative = slice_example(problem; sweeps)
summary(posterior(alternative, InfectedBy(3, 2)))
