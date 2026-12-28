# Plotting methods

Load a Makie backend to draw a figure. Methods with a final `!` add a panel
to a position such as `figure[1, 2]` or to an existing axis. Keep the
returned handle when you want to change the labels or inspect the series.

```@docs
Pathogen.posteriorplot
Pathogen.posteriorplot!
Pathogen.precisionplot
Pathogen.precisionplot!
Pathogen.processplot
Pathogen.processplot!
Pathogen.evidenceplot
Pathogen.evidenceplot!
Pathogen.stateplot
Pathogen.stateplot!
Pathogen.epidemicplot
Pathogen.epidemicplot!
Pathogen.timelineplot
Pathogen.timelineplot!
Pathogen.transmissionplot
Pathogen.transmissionplot!
Pathogen.genealogyplot
Pathogen.genealogyplot!
Pathogen.locationplot
Pathogen.locationplot!
Pathogen.traceplot
Pathogen.traceplot!
Pathogen.diagnosticplot
Pathogen.diagnosticplot!
Pathogen.pilotplot
Pathogen.pilotplot!
Pathogen.predictiveplot
Pathogen.predictiveplot!
Pathogen.explore
```
