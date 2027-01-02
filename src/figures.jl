# Defining these functions here lets the numerical package document the
# interface. Loading Makie supplies their methods through the extension.

"""
    posteriorplot(result; prior=nothing, logscale=false, examples=nothing, group_from=nothing)
    posteriorplot(sources; acquisition, cutpoints)
    posteriorplot(x, y; bins=40)

Show the possible outcomes of a question and their posterior probabilities.
For an acquisition date, read the probability that the episode occurred
before interpreting its conditional date distribution. For a parameter,
supply its prior distribution to compare what the data added. A collection
of compatible answers can compare people or trace infectiousness over time.

For counts, use `group_from=20` to combine 20 and all higher counts
in one bar labelled ≥20 if any mass lies above 20. This changes only
the display. The returned panel's `series` still contains each count.

Pass two continuous [`ParameterValue`](@ref) results from the same
selected histories to see their joint distribution. Each cell shows the
total posterior weight of the parameter pairs in that cell. Set `bins`
to the number of equal-width intervals on each axis. The final bin
includes the maximum on each axis.

For a vector of [`InfectedBy`](@ref) results, pass the matching
[`InfectionDate`](@ref) result as `acquisition` and increasing time
`cutpoints` to show source probabilities by acquisition interval.
Each interval includes its right endpoint. The probabilities in each
column condition on acquisition in that interval. Unlisted sources
share a row. The final column averages over all acquisition dates.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function posteriorplot end

"""
    posteriorplot!(panel, result; prior=nothing, logscale=false, examples=nothing, group_from=nothing)

Add the view described by [`posteriorplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function posteriorplot! end
export posteriorplot, posteriorplot!

"""
    precisionplot(result; legend=true, running=false)

Check how well the simulation estimates the answer. For chains, compare
estimates and the frequency of an episode. Use `running=true` to plot
each chain's mean of the defined answers so far. Missing episodes leave
gaps. The diagnostics still use the original draws. For small particle
samples, inspect individual weights and shared ancestry. With more than
32 particles, compare the cumulative weights of the largest contributors
before and after grouping by initial ancestor. An interval for an infection
date measures something different from the simulation error of its mean.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function precisionplot end

"""
    precisionplot!(panel, result; legend=true, running=false)

Add the view described by [`precisionplot`](@ref) to a figure position or an
existing axis. A figure position gives the chain legend its own row.
On an existing axis use `legend=false` to supply your own key.
"""
function precisionplot! end
export precisionplot, precisionplot!

"""
    processplot(process)

Read a disease process or model as a set of allowed changes of state.
An open circle marks the starting state and a filled circle the destination.
Rows separate competing causes with the same endpoints.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function processplot end

"""
    processplot!(panel, process)

Add the view described by [`processplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function processplot! end
export processplot, processplot!

"""
    evidenceplot(study; example=nothing, labels=nothing)

Place visits, reports, specimen dates and known restrictions on a common
time axis. A missed test differs from a negative result. Supply an example
history to see which inferred events could have generated the records.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function evidenceplot end

"""
    evidenceplot!(panel, study; example=nothing, labels=nothing)

Add the view described by [`evidenceplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function evidenceplot! end
export evidenceplot, evidenceplot!

"""
    epidemicplot(source; quantity=:prevalence, state=nothing, times=nothing, style=:auto, level=0.95, examples=0, rng=nothing)

Count people in a state or episodes beginning in each time interval.
Choose `:incidence` for new episodes. For prevalence, the default counts
infectious people. A fit or posterior result shows the probability of
each count in each column using all selected histories and their weights.
Prevalence columns show snapshots at the nearest requested time. Incidence
columns span the actual intervals `(left, right]`. See
[`epidemic_trajectory`](@ref) with `distribution=true` for the numbers.

Choose `style=:interval` for a mean and pointwise interval. Supplying
`examples` (a `RealizationSet` or a count with an explicit `rng`) opts into
this style. A single history shows its count over time.
Use `:peak_time` to find the peak in each history before
summarizing dates. Other summaries include `:people`, `:episodes`,
`:first_acquisition` and `:peak`.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function epidemicplot end

"""
    epidemicplot!(panel, source; quantity=:prevalence, state=nothing, times=nothing, style=:auto, level=0.95, examples=0, rng=nothing)

Add the view described by [`epidemicplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function epidemicplot! end
export epidemicplot, epidemicplot!

"""
    stateplot(source; state=nothing, people=nothing, person=nothing, times=nothing,
              stacked=false, examples=nothing, labels=nothing)

Compare people over time on a common probability scale. The default
counts infectious states in the selected histories. Choose `state=:E`
to ask about exposure, for example. Visits are shown where available.
Restrict the roster with `people` and choose a `person` for a detailed
view of all their states. For up to twelve query times, concentric circles
mark equal probabilities. Set `stacked=true` to stack state probabilities.
Supply a [`RealizationSet`](@ref) to show individual paths below the
probabilities. Each path belongs to one whole outbreak.

See [`state_probabilities`](@ref) for the underlying numerical table.
"""
function stateplot end

"""
    stateplot!(panel, source; kwargs...)

Add [`stateplot`](@ref) to a grid position in an existing figure.
"""
function stateplot! end
export stateplot, stateplot!

"""
    timelineplot(example; labels=nothing, person=nothing, episode=1, time=nothing)

Read changes of state from left to right, with a separate row for each
person. Episode numbers distinguish repeated acquisitions by the same
person. Supply a study time to mark it across the roster.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function timelineplot end

"""
    timelineplot!(panel, example; labels=nothing, person=nothing, episode=1, time=nothing)

Add the view described by [`timelineplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function timelineplot! end
export timelineplot, timelineplot!

"""
    transmissionplot(source; episode=nothing, estimator=nothing)

Show the possible origins of a particular episode. A source result
carries its episode, estimator and retained histories into the plot.
For a fit, request the episode explicitly to look beyond the first.
A fit gives a matrix
of marginal probabilities. A selected outbreak gives a coherent network,
including outside introductions. A set of examples shows alternative
networks side by side. Combining likely arrows can create a cycle that
never occurred in any of the selected histories.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function transmissionplot end

"""
    transmissionplot!(panel, source; episode=1)

Add the view described by [`transmissionplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function transmissionplot! end
export transmissionplot, transmissionplot!

"""
    genealogyplot(example; labels=nothing, person=nothing, episode=1, time=nothing)

Draw the dated ancestry of sampled sequences for one selected outbreak.
Leaves are samples. A branch can predate the corresponding transmission.
Separate roots are possible when the data support multiple introductions.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function genealogyplot end

"""
    genealogyplot!(panel, example; labels=nothing, person=nothing, episode=1, time=nothing)

Add the view described by [`genealogyplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function genealogyplot! end
export genealogyplot, genealogyplot!

"""
    locationplot(example; population, x=nothing, y=nothing, time=nothing)

Map the state of each person at a chosen time. Coordinates come from
the roster. The default looks for x and y or longitude and latitude.
Supply column names to use other coordinates. The location panel reports
when a person has no recorded position.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function locationplot end

"""
    locationplot!(panel, example; population, x=nothing, y=nothing, time=nothing)

Add the view described by [`locationplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function locationplot! end
export locationplot, locationplot!

"""
    traceplot(result; occurrence=false, legend=true)

Follow an answer along the original sampling clock. An absent episode
leaves a gap in the date trace. Use `occurrence=true` to inspect when the
episode is present, or supply a fit and `component=:posterior` to inspect
the saved log posterior. Weighted particles have no sweep order.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function traceplot end

"""
    traceplot!(panel, result; occurrence=false, legend=true)

Add the view described by [`traceplot`](@ref) to a figure position or an
existing axis. A figure position gives the chain legend its own row.
On an existing axis use `legend=false` to supply your own key.
"""
function traceplot! end
export traceplot, traceplot!

"""
    diagnosticplot(fit; kind=:moves)

Compare proposal movement by chain. Choose `:parents` to look for changes
in the assigned source. For a tempered fit the default is `:exchanges`,
which summarizes movement between genetic likelihood powers.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function diagnosticplot end

"""
    diagnosticplot!(panel, fit; kind=:moves)

Add the view described by [`diagnosticplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function diagnosticplot! end
export diagnosticplot, diagnosticplot!

"""
    predictiveplot(study, replicates; statistic=nothing, label=nothing)

Compare the original records with observations from `posterior_predictive`.
Replicates can repeat measurement of one outbreak or follow new outbreaks
from the same initial states. Use one of these designs per panel.

Load a Makie backend such as CairoMakie. Return a new figure.
"""
function predictiveplot end

"""
    predictiveplot!(panel, study, replicates; statistic=nothing, label=nothing)

Add the view described by [`predictiveplot`](@ref) to a figure position or an
existing axis. Keep the returned handles to inspect or label the panel.
"""
function predictiveplot! end
export predictiveplot, predictiveplot!

"""
    explore(source; draw=1, time=nothing, person=nothing, episode=nothing, return_controls=false)

Follow one saved outbreak across a timeline, prevalence curve, map,
transmission network and genealogy. Supply a fit, a posterior result or
a set of examples. Browsing does not alter the posterior summary or
generate new transmission links. Select `realizations` first if the
source model integrated over possible parents.

CairoMakie produces a still image. A live Makie session lets the reader
change the selection. With `return_controls=true`, the returned object
exposes the figure, current outbreak, controls and axes. For example,
`view.controls.draw[] = 2` changes all five panels together.
"""
function explore end
export explore
