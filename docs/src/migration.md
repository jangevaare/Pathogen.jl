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
| A stored sum of log densities | Inspect `draw.components` or recompute `logtarget(problem, draw.state)`. |

## Choose follow-up separately from surveillance

Use `conditioning=:fixed` for a known study window. Include waiting time
before the first event and after the last one. An uneventful study is
informative about rates.

Use `conditioning=:first_event` for a known set of events when the first
event defines the start. Its identity contributes its share of the total
rate and scoring ends at the last event. A date bound limits which histories
are possible. It does not give a reporting probability.

## Continue a fit reproducibly

Use `iterate!` to continue a fitted chain with its own random stream and
frozen proposal settings. Save the entire fit for continuation within the
same package environment. A table of answers cannot restore a chain.
For a complete example, see [two people, three visits](first-study.md).
