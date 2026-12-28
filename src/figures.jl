"""
    posteriorplot(data; options...)

Summarize a posterior result on the scale of the question.
Load a Makie backend such as CairoMakie to create the figure.
"""
function posteriorplot end
export posteriorplot

"""
    posteriorplot!(panel, data; options...)

Summarize a posterior result on the scale of the question.
Supply a position in an existing Makie figure for this panel.
"""
function posteriorplot! end
export posteriorplot!

"""
    precisionplot(data; options...)

Inspect sampling error and diagnostics separately from uncertainty about the outbreak.
Load a Makie backend such as CairoMakie to create the figure.
"""
function precisionplot end
export precisionplot

"""
    precisionplot!(panel, data; options...)

Inspect sampling error and diagnostics separately from uncertainty about the outbreak.
Supply a position in an existing Makie figure for this panel.
"""
function precisionplot! end
export precisionplot!

"""
    processplot(data; options...)

Draw the allowed changes of state and their causes.
Load a Makie backend such as CairoMakie to create the figure.
"""
function processplot end
export processplot

"""
    processplot!(panel, data; options...)

Draw the allowed changes of state and their causes.
Supply a position in an existing Makie figure for this panel.
"""
function processplot! end
export processplot!

"""
    evidenceplot(data; options...)

Place observations and known event times on the study calendar.
Load a Makie backend such as CairoMakie to create the figure.
"""
function evidenceplot end
export evidenceplot

"""
    evidenceplot!(panel, data; options...)

Place observations and known event times on the study calendar.
Supply a position in an existing Makie figure for this panel.
"""
function evidenceplot! end
export evidenceplot!

"""
    epidemicplot(data; options...)

Show prevalence or incidence over follow-up.
Load a Makie backend such as CairoMakie to create the figure.
"""
function epidemicplot end
export epidemicplot

"""
    epidemicplot!(panel, data; options...)

Show prevalence or incidence over follow-up.
Supply a position in an existing Makie figure for this panel.
"""
function epidemicplot! end
export epidemicplot!

"""
    timelineplot(data; options...)

Show one row per person and the timing of their episodes.
Load a Makie backend such as CairoMakie to create the figure.
"""
function timelineplot end
export timelineplot

"""
    timelineplot!(panel, data; options...)

Show one row per person and the timing of their episodes.
Supply a position in an existing Makie figure for this panel.
"""
function timelineplot! end
export timelineplot!

"""
    transmissionplot(data; options...)

Trace the origins of infections in one or more complete outbreaks.
Load a Makie backend such as CairoMakie to create the figure.
"""
function transmissionplot end
export transmissionplot

"""
    transmissionplot!(panel, data; options...)

Trace the origins of infections in one or more complete outbreaks.
Supply a position in an existing Makie figure for this panel.
"""
function transmissionplot! end
export transmissionplot!

"""
    genealogyplot(data; options...)

Show the dated ancestry of sequence samples.
Load a Makie backend such as CairoMakie to create the figure.
"""
function genealogyplot end
export genealogyplot

"""
    genealogyplot!(panel, data; options...)

Show the dated ancestry of sequence samples.
Supply a position in an existing Makie figure for this panel.
"""
function genealogyplot! end
export genealogyplot!

"""
    locationplot(data; options...)

Locate people and their infection states on the study map.
Load a Makie backend such as CairoMakie to create the figure.
"""
function locationplot end
export locationplot

"""
    locationplot!(panel, data; options...)

Locate people and their infection states on the study map.
Supply a position in an existing Makie figure for this panel.
"""
function locationplot! end
export locationplot!

"""
    traceplot(data; options...)

Follow a sampled value over the original sweep numbers.
Load a Makie backend such as CairoMakie to create the figure.
"""
function traceplot end
export traceplot

"""
    traceplot!(panel, data; options...)

Follow a sampled value over the original sweep numbers.
Supply a position in an existing Makie figure for this panel.
"""
function traceplot! end
export traceplot!

"""
    diagnosticplot(data; options...)

Inspect movement within the chains or across genetic powers.
Load a Makie backend such as CairoMakie to create the figure.
"""
function diagnosticplot end
export diagnosticplot

"""
    diagnosticplot!(panel, data; options...)

Inspect movement within the chains or across genetic powers.
Supply a position in an existing Makie figure for this panel.
"""
function diagnosticplot! end
export diagnosticplot!

"""
    pilotplot(data; options...)

Compare the cost and precision of the candidate schedules.
Load a Makie backend such as CairoMakie to create the figure.
"""
function pilotplot end
export pilotplot

"""
    pilotplot!(panel, data; options...)

Compare the cost and precision of the candidate schedules.
Supply a position in an existing Makie figure for this panel.
"""
function pilotplot! end
export pilotplot!

"""
    predictiveplot(data; options...)

Compare observed records with simulated replicates.
Load a Makie backend such as CairoMakie to create the figure.
"""
function predictiveplot end
export predictiveplot

"""
    predictiveplot!(panel, data; options...)

Compare observed records with simulated replicates.
Supply a position in an existing Makie figure for this panel.
"""
function predictiveplot! end
export predictiveplot!

"""Inspect different views of the same sampled history in a linked figure."""
function explore end
export explore
