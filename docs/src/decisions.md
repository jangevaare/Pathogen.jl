# Choose a model for your study

Begin with the denominator. A list of positive reports tells you who was
recorded. The **roster** lists everyone whose infection history you model.
A person can transmit infection without ever being tested. **Surveillance
coverage** describes who could be observed and when. The individuals
in your roster can also be herds or plants if each has its own state
and history.

## What can you observe?

| You have | Specify | What can change in a fit? |
|:--|:--|:--|
| Repeated tests, with dates of visits | `VisitSchedule` and a result for each scheduled visit | Whole paths between observations, including a missed infection |
| Symptom reports or admission dates | `DelayedReports` names the transition that starts the delay, such as symptom onset. Specify detection, delay and coverage. | The transition date can differ from the report date. Use `recurrent=true` if each eligible onset can generate a report. |
| Both visits and reports | `IndependentObservations` if they are conditionally independent, or `CallbackObservation` | Paths given the combined evidence |
| Reliable event times or intervals | `EventWindow` for the corresponding transition and occurrence | A window requires that event to occur inside it. Exact times stay fixed. Other events can change. |
| A complete history for one person | Supply the complete event list in `fixed_paths` | Everyone else's unknown paths can change |
| A fixed set of cases, with bounds on delays | `CaseReports` with dates and delay bounds | The recorded case set stays fixed. Dates and sources can change. |
| Counts of new cases by day | [`estimate_Rt`](reproduction.md) with separate local and imported counts, or explicit assumptions about introductions | A reproduction number for each window, given a distribution for the time from one infection to the next |

A **calendar date** rarely gives an exact time. If Tuesday runs from
day 1 to day 2 and person 2 first acquired infection sometime on Tuesday,
use `EventWindow(2, :acquire, 1.0, 2.0)`. Use `EventWindow(2, :acquire, 1.25)`
only if that acquisition was known to occur exactly at day 1.25. Two
events in the fixed-window graph cannot share an exact time. If Tuesday
was the *report* date, allow for the delay from infection to reporting.

For daily counts, match the interval assumption to the dates you have.
A change in testing or reporting delays can shift the curve even with
unchanged transmission. The [notification example](reproduction.md)
shows what can happen if the analyst also groups introductions with
infections acquired locally.

A visit is **conditionally independent** of a report when, given the
history and parameters, learning the report does not change the chance
of the visit result. A confirmatory test triggered by symptoms can
violate this assumption. Work through [observation models](surveillance.md)
before fitting data from more than one source.

A **known person without tests** can still appear in a transmission
chain. A population with an unknown number of members requires a different
model. If all you know is a total, treat any constructed individual
covariates as assumptions. The [synthetic contact exercise](endpoints.md)
shows how much this choice can matter.

## What disease course is plausible?

An **acquisition** is the start of an infection episode. **Infectiousness**
is the ability to contribute to someone else's acquisition rate. The two
need not begin together.

| Course | Sequence | Use when |
|:--|:--|:--|
| `SI(acquisition)` | S → I | An infection persists through follow-up |
| `SIR(acquisition, recovery)` | S → I → R | A person leaves the infectious group once |
| `SEI(acquisition, progression)` or `SEIR(acquisition, progression, recovery)` | S → E → I, with optional R | Someone can be infected before they are infectious |
| `SIS(acquisition, recovery)` | S → I → S | Recovery allows immediate reinfection |
| `SIRS(acquisition, recovery, waning)` or `SEIRS(acquisition, progression, recovery, waning)` | R → S after recovery | Protection can wane |
| [Custom transitions](histories.md) | Named states and edges | Illness can branch by severity or have several infectious stages |

S means susceptible, E means exposed and still latent, I means infectious,
and R means removed from transmission. A **latent period** ends when
infectiousness begins. An **incubation period** ends when symptoms begin.
A test might be positive during either period. Choose the states that a
test can detect.

A constant exit rate implies an exponential waiting time. An individual
who has been in that state for five days has the same remaining wait
distribution as someone just entering it, given unchanged conditions.
To represent narrower durations, use multiple successive stages with a
rate for each. For a fixed event with a known date, use an event constraint.
See the [history guide](histories.md) for the exact rate assumptions.

## Do the sources matter?

At time ``t``, **hazard** means the instantaneous rate of a transition
given what has happened so far. For a susceptible person `i`, we can
write the total acquisition hazard as

```math
h_i(t) = \epsilon_i(t) + \sum_{j\ne i} w_{ji}(t).
```

The outside contribution ``\epsilon_i(t)`` is often called a spark.
An eligible person `j` contributes ``w_{ji}(t)``. An ineligible person
contributes zero. A household indicator, distance or a shared room can
change that rate. The data for these effects are **covariates**, measured
characteristics used to explain differences in risk.

| Family | What a draw keeps | When to choose it |
|:--|:--|:--|
| `ILM` | Dates, states and parameters | Infer risks or histories. A total rate is enough. When individual contributions exist, [recover sources later](../examples/attribution/attribution.ipynb). |
| `TNILM` | The same information and a parent or outside origin for each acquisition | Keep complete networks in the fit or use evidence on links |
| `PhyloILM` | Episode links, history and parameters, scored with dated sequences | [Use an alignment](genetics.md) and a substitution model to inform ancestry |

For a particular history **and rate parameters**, divide a possible
source's contribution by the total rate just before acquisition. This
works when no further evidence or prior weights affect the links.
For uncertain dates or rates, average the probabilities over matching
draws in which the episode occurred. Report the chance of the episode
itself separately. Network priors can restrict the possible parents.
Genetic evidence can make one person's parent depend on other links.
Keep those links together within each draw.

### Four different kinds of connection

Consider A infecting B, followed by recovery of A and reinfection from B.

![A tests negative on days 0 and 5. Between tests A acquires infection, infects B and recovers. B then infects A on day 6.](assets/episodes.svg)

1. A **disease graph** permits the state changes S → I → S.
2. The **risk model** permits A to influence B and B to influence A.
3. The **transmission network** contains the realized links A₁ → B₁ → A₂.
   A person-level matrix would conceal which episode came first.
4. The **genealogy** connects genetic samples through common ancestors
   at particular times. Some people along a transmission chain may
   have no sample.

To estimate the probability of this whole return chain, count draws in
which both links are present and divide by the total number of draws.
Include draws where A has no second episode. Use the saved networks
or, in a decomposable ILM with no link-dependent evidence, draw a whole
network given each history and its rates. Multiplying two average link
probabilities loses the dependence between them.

## Set the time window before choosing a sampler

For each proposed history, fixed follow-up scores the time from entry
to the first event and the time from the last event to the end. A
history with no events contributes the probability of staying in the
entry states for the whole period. A week with no clinic visits can
still include infections and recoveries.

In a **one-pass fit**, you specify which people experienced each
stage. Keep everyone at risk in `Population`. For example, in a class
of 24 children with eight known infections, keep the other 16 in the
analysis. Their time at risk matters. For a child known to have stayed
susceptible, use `nothing` for that child's onset in `CaseReports`.
If infection status is unknown, use `missing` and model that uncertainty
with fixed follow-up, hidden paths and an [observation model](surveillance.md).

When inspections are irregular, give each person the appropriate
interval. For example, suppose the first positive inspections were
on days 8 and 12. The preceding negative inspections were on days
5 and 8. A third person remained negative throughout.

```julia
cases = CaseReports([8, 12, nothing]; delay=[(0, 3), (0, 4), (0, 0)])
```

This assumes that the state change makes a case detectable immediately
and that detection is perfect at each inspection. The last pair is
ignored because the third person had no onset. Use `removal_delay` in
the same way for removal reports. When an inspection can miss a case,
consider [a model for the test results](surveillance.md) instead.

With `conditioning=:first_event`, the likelihood conditions on a jump
at the first event time and stops at the last jump. It omits both end waits.
This preserves the interpretation of existing analyses.
Read the [migration notes](migration.md) before
moving between conventions. Then use [the choice of updates](choosing.md)
to decide how to explore the histories your study permits.
