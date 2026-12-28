# Moving an analysis to Pathogen 0.6

Rebuild each analysis from its records, assumptions and seeds. Saved chains
and serialized objects from earlier versions cannot be resumed in 0.6.
Keep the original environment available if you need to reproduce old results.

| Earlier analysis | How to express the study now |
| --- | --- |
| Separate event-date columns | Put all events in one time-ordered `History`. Give each acquisition its own episode. |
| One fixed disease course | Choose `SIR`, `SEIR`, `SIS` or define transitions with `DiseaseProcess`. |
| Arrays of positional parameters | Give rates and their priors names, such as `contact` and `recovery`. |
| Sentinel dates for people infected before entry | Supply the state at entry. A known absence is `nothing` in case reports. An unknown status is `missing`. |
| Delay bounds on reported cases | Use `CaseReports`. Link onset and exposure with a duration to enforce the latent period. |
| An initial history that silently fixes a person | Put known paths in `fixed_paths` before planning. |
| Cases known to have occurred in an unknown order | Use `UnorderedCaseDates([1, 2], [1.0, 2.0])` for the two-person SI example. |
| A list of people whose paths can change | Supply the other people's complete histories in `fixed_paths`. An empty event vector fixes the entry state for all of follow-up. |
| Source weights and reported links stored in the same type | Use `TransmissionNetworkPrior` for weights, `source_probabilities` for episodes and `link_frequencies` for equally weighted one-pass networks. |
| Long model aliases | Use `TNILM` to retain links and `PhyloILM` to include sequence evidence. |
| A stored sum of log densities | Inspect `draw.components` or recompute `logtarget(problem, draw.state)`. |

## Choose follow-up separately from surveillance

Use `conditioning=:fixed` for a known study window. Include waiting time
before the first event and after the last one. An uneventful study is
informative about rates.

Use `conditioning=:first_event` for a known set of events when the first
event defines the start. Its identity contributes its share of the total
rate and scoring ends at the last event. Bind the full case series with
`constraints=CaseReports(...)` or supply `event_roster=history`. The roster
records which transitions occurred for each person and in what order.
Their dates remain uncertain unless you bind dates or fixed paths too.
A starting history cannot add evidence. Date bounds alone do not specify
a reporting probability.

## Plot the fitted study

Load a Makie backend such as CairoMakie alongside Pathogen to enable
the [plotting functions](plotting.md). Use `pilotplot(plan)` to see
which strategy a pilot selected. For a fitted question, pass the same
result to `posteriorplot(result)` and `precisionplot(result)` to
compare uncertainty in the answer with simulation error.

Each [example notebook](examples.md) now runs on its own. Use the
illustrated pages to inspect full fits or download the notebook and
choose the short run to try the plotting calls.

## Continue a fit reproducibly

Use `iterate!` to continue a fitted chain with its own random stream and
frozen proposal settings. Save the entire fit for continuation within the
same package environment. A table of answers cannot restore a chain.
For a complete example, see [two people, three visits](first-study.md).
