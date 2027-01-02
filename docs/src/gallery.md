# A figure for each question

A full outbreak analysis can give you a probability, a count, a date or
a pair of related parameters. This gallery uses the complete posterior
distributions from the linked notebooks. Run the corresponding notebook
to obtain the fit used in each section. Loading CairoMakie makes the
plotting methods available.

| Question | Look at |
| --- | --- |
| Who could have been the source? | One column of the source heat map |
| How many introductions occurred? | The probability of each integer count |
| How does detection affect the result? | Two distributions on the same axes |
| Which rates fit together? | The joint probability in each cell |
| Can a new series reproduce the peak and final count? | The joint prediction for both counts |
| When was someone infected, if at all? | The chance of infection and the distribution of dates given infection |

## Does the acquisition date change the possible sources?

In [Hagelloch](../examples/hagelloch/hagelloch.ipynb), children 1, 2 and
3 lived at the same address. The model gives children 1 and 2 equal
shares of the rate whenever both could have infected child 3. Why does
one have a much higher posterior probability overall?

```julia
acquired, status, source = answers[9:11]
links = [InfectedBy(3, j; estimator=source.estimator) for j in (1, 2, 5, 0)]
candidates = posterior(fit, links)
posteriorplot(candidates; acquisition=acquired, cutpoints=20:23,
              title="Possible sources for child 3 by acquisition day",
              figure=(size=(820, 390),))
```

![Source probabilities for child 3 by acquisition interval. Child 2 is ruled out for the first two intervals and becomes more plausible for later acquisitions.](assets/hagelloch-sources.png)

**Read a column.** Each column gives the probability of each source
given that child 3 acquired infection in that interval. A cutpoint
belongs to the interval on its left. Child 2 could first become
infectious on day 21. The first two columns exclude that link.

**Read a row.** The percentages under the date headings say how much
posterior mass each interval carries. Weight the row entries by those
percentages to recover the **All dates** probability, up to rounding.
A large share in a rare interval can still contribute little overall.

Use the same recipient, episode and draws for all answers. Source zero
means outside the roster. The last row collects the unlisted sources,
so naming fewer people leaves the other probabilities unchanged.
A dash means no sampled acquisition fell in the interval. Check
`source_ranking(source)` for the full list.

### Check the reasoning on two possible dates

In [Source attribution](../examples/attribution/attribution.ipynb), A and
B acquired infection on days 1 and 2, but the order is unknown. C was
infectious at entry. If B was first, C was the only possible source.
If B was second, A supplied 99% of B's rate.

![When B was infected on day 1, C was the only possible source. On day 2, A was the likely source.](assets/attribution-17.png)

The two orders are equally likely by symmetry. The probability that A
infected B is therefore 0.5 × 0.99 = **49.5%**. The last column estimates
this probability using the sampled acquisition dates.

## How many introductions occurred?

The dates in Hagelloch require at least three outside introductions.
What probability remains for much larger numbers?

```julia
posteriorplot(answers[8]; group_from=20,
              title="Outside introductions, including the first")
```

![Posterior distribution of the number of introductions in Hagelloch, including the first infection.](assets/hagelloch-introductions.png)

The last bar groups counts of 20 or more. To find the chance of at
least ten introductions, include the whole right tail. The table
retains the probability of each individual count.

```julia
mass = answers[8].distribution
sum(mass.probabilities[mass.values .>= 10])
```

In the full fit, the probability of ten or more introductions was **23%**.

A sampled network supplies one count. When the calculation averages
over possible parents, a single history can support many counts.
Pathogen averages the distributions across histories. A histogram of
the expected counts would lose the uncertainty about assignments.

## Does allowing for uncertain detection change the answer?

The [severity study](../examples/progression/progression.ipynb) fits
one model with detection of severe illness fixed at 90% and another
where this probability is estimated. The panels share both axes.

![Posterior probabilities of the number of severe illnesses among 20 people with detection fixed or estimated.](assets/progression-18.png)

Sum the **probabilities from 10 upwards** in each panel. These give
one estimate per model of the chance that at least half of the 20 people
became severely ill. The notebook’s `describe_burden` function computes
both sums. Someone can develop severe illness without generating a report.

## Which rates fit together?

The [Hagelloch fit](../examples/hagelloch/hagelloch.ipynb) estimates a
spatial scale and a distance exponent. The scale gives the daily rate at
one metre. The nearest distinct addresses are about 7.9 metres apart.

```julia
posteriorplot(answers[3], answers[4]; bins=40,
              title="Which spatial rates and distance exponents fit together?",
              axis=(xlabel="Spatial scale per day", ylabel="Distance exponent"))
```

![Joint probability of the scale and distance exponent. Higher spatial scales tend to occur with steeper declines over distance.](assets/hagelloch-joint.png)

Here **the whole grid sums to 100%**. Each cell receives the weight
of draws in which both parameters fall in its ranges. The pattern
shows how a higher rate at one metre and a steeper decline can give a
similar rate at an observed distance. To estimate a rate there, use
paired values from each draw. Changing the number of bins changes the
area and hence the probability of a cell.

For individual parameters, see how the [transmission network
notebook](../examples/sir/sir.ipynb) overlays the prior on the posterior
with `posteriorplot!`. The same method accepts an estimated molecular
clock rate. Use `logscale=true` for strictly positive quantities when
ratios are more informative than differences.

## When was A infected, if at all?

The [dated specimens study](../examples/phylo/phylo.ipynb) allows an
unobserved intermediary. Some histories have no infection date for A.
The plot reports the probability that A acquired infection. It then
shows the distribution of dates **given that acquisition occurred**.

```julia
particle_date = posterior(particles_by_evidence[:match], InfectionDate(1))
posteriorplot(particle_date; wrap=72,
              title="A’s first acquisition with matching specimens")
```

![Probability of an acquisition for A and cumulative distribution of the first acquisition time among particles with that episode.](assets/phylo-date.png)

The probability of a date by a particular day across **all** histories
equals the probability that the episode occurred times the conditional
cumulative probability on that day. An absent episode has no date.
[Check both denominators by hand](posterior.md).

### How much weight does each particle carry?

```julia
precisionplot(particle_date; wrap=72)
```

![Cumulative weight of particles and initial lineages that contribute to the acquisition date.](assets/phylo-22.png)

Read across at 75%. How many particles account for that much of the
probability? How many distinct starting lineages? A much steeper
lineage curve indicates that many particles have the same ancestors.

## Can the model reproduce two features at once?

In the [staff onset study](../examples/onsets/onsets.ipynb) the total
number of reports looks fairly typical. Compare the largest daily count
with the count on the final day **in the same simulated series**.

![Joint distribution of simulated peaks and final counts. The circle marks the observed pair of ten and zero.](assets/onsets-paired.png)

A peak of ten or more was plausible. So was a day without any reports
at the end of follow-up. Fewer than one simulation in a thousand
combined the two. The blank region is impossible because the final
count cannot exceed the peak.

See [questions about an outbreak](questions.md) for routes, recurrence
and custom counts, [counts and states](plotting.md) for change over
time and [diagnostic plots](diagnostic-plots.md) for simulation error.
