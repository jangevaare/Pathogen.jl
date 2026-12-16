# A later extension to variable histories

The current samplers keep the observed roster of events fixed. For recurrence,
give each allowed transition in a disease-state graph a stable ID. Parallel
mechanisms, competing exits and returns to susceptibility can then coexist.
A contact network describes possible exposures. A realized history records
an initial state and timed jumps for each person, including an episode ID and
a parent episode or an external or anonymous source. A₁ → B₁ → A₂ has a
valid time order. A graph with one vertex per person would lose both episode
identity and that order. Cluster summaries would need an explicit choice of
episode or individual as the unit.

Future sampling has to distinguish event presence from time given presence.
Keep the fixed-dimensional risk and observation updates conditional on the
current complete paths. An update that adds or deletes an episode must also
update dependent parent choices, affected reports and any downstream paths
whose support changes. Candidate kernels include whole-person or joint path
proposals, uniformization where the process is Markov with a suitable rate
bound, and reversible dimension-changing moves. Rebuild the conditional
density and any affected caches after the path update. Check tiny cases
against enumerated histories and simulated coverage before scaling up.

A separate observation model should both generate and score reports, delays,
testing opportunities, negative tests, severity, covariates and coverage.
With complete follow-up, at most one report after onset `u`, reporting
probability `π` and conditional delay CDF `F`, silence up to `T` contributes
`1 − π F(T − u)`. Silence, no test and no coverage carry different information.
Validate under censoring, ascertainment and interventions triggered by a
report. Synthetic locations can test software but cannot reconstruct an
original spatial likelihood or a field transmission link.

Keep ε as the outside hazard. When two contacts are conditionally independent
given a common random risk `q`, their joint probability is `E[q²]`. Independent
sparks matching their marginals give `E[q]²`, a difference of `Var(q)`. Test
that difference explicitly and report total unresolved pressure whenever a
split into outside and hidden local sources is weakly identified. At larger
scales, compare explicit contacts plus anonymous groups or sparse mixing with
full replay on small instances. State any approximation and the conditions
needed for an exact aggregation.
