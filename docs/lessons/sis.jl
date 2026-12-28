# %% markdown
# # Could A have recovered between negative tests?
#
# A tested negative twice and missed the middle visit. B became infected at a known time.
# An SIS model allows recovery and another acquisition. B can infect A even after A has recovered.
# The [study definition](first_study.jl) uses the same visits to generate new records and to fit the observed ones.

# %% code
using Pathogen, DataFrames, Random, CairoMakie
CairoMakie.activate!(type="png")
full = get(ENV, "PATHOGEN_FULL_RUN", "false") == "true"
sweeps = full ? 10_000 : 100
# The short run checks that the analysis works. Inspect precision before reporting an estimate.
include("first_study.jl")
study = TwoPersonStudy.analyse(; full, sweeps)
fit = study.fit
posterior_estimates(fit)

# %% markdown
# ## Read the answer
#
# The chance that A was ever infected is about 52.31%. The chance that A was infectious at the last visit is about 27.96%.
# Recovery explains the gap. A missed visit contributes no test result. See the [independent calculation](../../../test/interaction_oracle.jl).

# %% code
answer = study.result
summary(answer)

# %% code | Prevalence in the pair over follow-up, with a pointwise interval and six possible outbreak curves.
epidemicplot(answer; examples=study.examples)

# %% code | A’s chance of being infectious at each visit and the six histories in the prevalence figure.
stateplot(answer; person=1, examples=study.examples, stacked=true)

# %% markdown
# ## What to check
#
# The probability that B infected A is conditional on A having an episode. The joint probability counts all histories.
# The exact answers are 37.55% and 19.64%. To examine possible explanations, inspect the six selected histories in `study.examples`.
# Repeat with a different seed to check the simulation error.
