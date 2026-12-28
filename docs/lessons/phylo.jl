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
fit = ContactSequences.analyse(:match; full, sweeps)
posterior_estimates(fit)

# %% markdown
# ## Read the answer
#
# Genetic evidence changes the weight of each plausible history. The table reports MCMC estimates. Compare them with a separately planned particle analysis below.
# Compare the exact intermediary probabilities when the two observed bases agree and when they differ.

# %% code
answer = posterior(fit, InfectedBy(2, 1))
display(summary(answer))
particles_by_evidence = Dict{Symbol, Any}()
for evidence in (:one, :match, :different)
    particle = ContactSequences.estimate(evidence; full, particles=full ? 4096 : 48)
    particles_by_evidence[evidence] = particle.run
    display((evidence, particle.reference, particle.path))
    display(particle.run.stages)
    display((sum(particle.run.weights), length(unique(particle.run.ancestors))))
end

# %% code | Estimated probability that A infected B in the MCMC analysis of matching specimens.
posteriorplot(answer)

# %% markdown
# ## How much information survived resampling?
#
# Use the same particle run for the matching specimens. Each point is a possible history in which A acquired infection.
# Several particles may descend from one earlier history. Compare the weights and the number of surviving ancestors.

# %% code | Particle weights and surviving lineages for A’s acquisition date with matching specimens.
particle_date = posterior(particles_by_evidence[:match], InfectionDate(1))
precisionplot(particle_date)

# %% markdown
# ## What to check
#
# A shared base can occur without direct transmission. Check the effective number of surviving ancestral lineages.
# Repeat the particle analysis independently to assess Monte Carlo error.
