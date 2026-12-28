# Choose what to show

A [posterior result](posterior.md) describes uncertainty about an outbreak.
A complete history illustrates one possible explanation. Keep all its
dates, links and samples together when comparing explanations.

Use `epidemic_trajectory(fit)` for prevalence at each time and
`epidemic_trajectory(fit; quantity=:incidence)` for new episodes in each
interval. Use `outbreak_measures(history)` to distinguish people from episodes.
A person who recovers and becomes infected again contributes two episodes.
The peak of an average curve can differ from the average of the individual peaks.

Use `transmission_probabilities(fit)` to compare possible sources and
`realizations` to select entire networks. A collection of likely arrows
may imply contradictory dates. Label the origin of any reconstructed links.
