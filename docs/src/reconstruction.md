# When several cases have identical sequences

Two people, A and B, have matching sequences. A was sampled first.
Could a third person, G, have infected both of them?

**Source support** is the probability of a particular source given the
records and the model. It depends on who could have transmitted when,
on the other plausible sources and on how much genetic change we expect
over time.

## First, work through two possibilities

G was infectious before follow-up and infected A on day 6.5. Either
G or A infected B. Both potential sources remain infectious. We have
a sample from A on day 9 and from B on day 10. We have no sequence
from G.

```@raw html
<div class="pg-lab" data-activity="ancestry"></div>
```

This model follows one lineage per infection episode. Each transmission
splits a lineage in two. Trace the branches back from the two samples.
Suppose B acquired on day 8. If A infected B, the lineages separate on
day 8. The sample from A
has one day of independent change and B has two, giving **three days**
of branch time. If G infected both, the lineages separated on day 6.5.
The branches add up to **six days**. Over a longer time we expect
more differences on average.

Assume the two sources contributed equally to B's infection risk. Use
a simple clock with ``λ=0.0001`` per day. With matching sequences the
probability that A infected B is about **90%**. With six differences
at the same dates the probability drops to **13%**. Change the clock,
dates or risk contributions before transferring this reasoning to your
study.

```@example twosources
include("docs/examples/dates-and-parents/two_sources.jl")
[TwoSources.compare(; day=d, differences=k)
 for d in (8.0,9.0,9.5) for k in (0,6)]
```

The [Julia script](../examples/dates-and-parents/two_sources.jl) checks
each result against the complete epidemic and genetic scores. Why do
the last two dates give the same probability? If A transmits **after**
A's sample was taken, trace B's ancestry back through the time of
transmission to that earlier sample. The path between samples then
spans one day in either case. The probability of the dates themselves
can still differ. We are comparing sources **at fixed dates**.

### Check the calculation

With the [JC69 clock](genetics.md), a site has four possible bases.
From any one base it can change to any of the other three, each at rate
``λ/4``. Given one observed base and a total distance ``d`` in days on
the tree, the probability of the same base in the other sample is
``s(d)=(1+3\exp(-λd))/4``. For one particular different base the
probability is ``c(d)=(1-\exp(-λd))/4``. With ``k`` differences at
10,000 independent sites the likelihood, up to common factors, is

```math
L(d)=s(d)^{10000-k}\ c(d)^k.
```

Let ``q`` be A's contribution divided by the total rate of B's acquisition.
For direct and shared-source distances ``d_A`` and ``d_G``, the
probability of direct transmission becomes

```math
\frac{q L(d_A)}{q L(d_A) + (1-q) L(d_G)}.
```

The other epidemic terms cancel because the dates are the same and
nothing else depends on which transmission occurred. With more samples,
a source change can affect several branches. Use the likelihood of the
[whole genealogy](genetics.md) then. A score based on just the closest
pair can miss those changes.

## A reconstruction with 30 simulated cases

The R package [outbreaker2](https://cran.r-project.org/package=outbreaker2)
supplies a [simulated outbreak](https://cran.r-project.org/web/packages/outbreaker2/refman/outbreaker2.html#fake_outbreak)
with one dated sample from each of 30 people. We know what happened in
that simulation. We can hide the answers and assess two ways of using
the same records.

1. Fit with **collection days and sequences**. R also uses the
   [generation interval distribution supplied with the data](https://rdrr.io/cran/outbreaker2/man/fake_outbreak.html),
   the probabilities of different delays between infection in a source
   and in a recipient. Julia specifies contact rates. Both analyses
   omit the provided contact data.
2. Inspect dates, alternative parents and introductions. An **introduction**
   here is an infection with a source outside the 30-person roster.
3. Only then compare with the simulated dates and parents.

We relabelled the cases with a random permutation because their original
IDs reveal infection order. The export applies that permutation to dates,
sequences and the hidden links. It stores 55 distinct patterns across
10,000 alignment columns, preserving their frequencies. Of the 10,000
sites, 9,921 are constant across all samples. They help estimate the clock.

Pay attention to **when the sequences represent each case**. The
[original simulator](https://github.com/cran/outbreaker/blob/1.1-8/R/simOutbreak.R#L354-L388)
assigned a sequence when infection occurred. The
[collection dates](https://github.com/cran/outbreaker/blob/1.1-8/man/simulated-outbreak-dataset.Rd#L16-L24)
came later. The Julia fit treats each sequence as an observation at
collection and allows the lineage to change up to that time. This
difference can affect support for a parent and the fitted rate of change.
The R fit uses one mutation probability per site for each direct link.
Even that model differs from the archived simulator. The simulator
[passes elapsed time to its mutation routine](https://github.com/cran/outbreaker/blob/1.1-8/R/simOutbreak.R#L381-L386).
The exercise compares reconstructions under different assumptions.

```@example parents
include("docs/examples/dates-and-parents/reconstruct.jl")
samples = DatesAndParents.observed()
group = filter(s -> s.sequence == samples[7].sequence, samples)
sort([(s.time,s.individual) for s in group])
```

Cases 18, 10, 7 and 20, in collection order, have identical sequences.
Case 7 was sampled on day 10. If collection can follow infection by
one, two or three days, its possible infection days are 9, 8 and 7.
Case 10 was sampled on day 9. Their infection windows overlap. An
earlier collection does not guarantee an earlier infection.

## Make the assumptions explicit

| Choice | R with outbreaker2 1.1.4 | Julia with Pathogen 0.6 |
|:--|:--|:--|
| Calendar | Integer days. Each delay of 1, 2 or 3 days has probability 1/3. | Continuous time. We allow acquisition between 3.5 and 0.5 days before collection. |
| Timing of transmission | Use the generation interval supplied with the example. It weights the time between acquiring infection and passing it on. | Everyone starts susceptible on day −1. Infectiousness begins at acquisition and persists through day 14. Each infectious person contributes a rate of 1/29 per susceptible person per day. |
| Introductions | Screen for cases poorly explained by a local link. Keep the screened set fixed during the comparison. | Set outside pressure to 0.01 per susceptible person per day and estimate who was infected from outside. At least one introduction is necessary. |
| Sequence evidence | Compare sequences on each internal link. Estimate ``μ``, a probability per site per transmission in this exercise. | Score all the samples on a dated tree. Estimate ``λ`` per day. Introductions trace back to a common ancestor on day −14. |
| Missing generations | Set one generation for each internal link. | A direct link joins two people on the roster. We include no additional unobserved people. |

The Julia bounds give three equal-width day bins. On this fixed list
of cases with constant delay density and all samples observed, the delay
density factor would be constant across allowed dates. This shortcut
may fail if the delay varies within those bounds, only some illnesses
are detected or follow-up truncates the delay. See [reports](surveillance.md).

The [Julia model](../examples/dates-and-parents/reconstruct.jl) includes
each person's time spent susceptible in this roster. It makes strong
assumptions about ongoing infectiousness and the origin of introductions.
The common root says the introductions are related. The choice of day
−14 is illustrative. The analysis cannot estimate community incidence
from the case list.

The [R model](https://pmc.ncbi.nlm.nih.gov/articles/PMC6196407/) weights
internal links using delays between infection dates. In this configuration
outbreaker2 [adds a small tail](https://github.com/cran/outbreaker2/blob/1.1.4/R/outbreaker_data.R#L114-L131)
to the supplied generation interval and normalizes the probabilities.
A long generation interval can still have support. Its [genetic score](https://github.com/cran/outbreaker2/blob/1.1.4/src/likelihoods.cpp#L95-L166)
uses pairwise differences. The two clock parameters have **different
units**. Compare questions about cases across the fits.

## Run the Julia analysis

Use the [documentation environment](examples.md) from the repository
root. The [fit script](../examples/dates-and-parents/reconstruct.jl) reads
[collection dates](../examples/dates-and-parents/sample.csv) and
[pattern counts](../examples/dates-and-parents/patterns.csv). Keep the
[licence](../examples/dates-and-parents/NOTICE.txt) with the example.

```julia
using Pathogen
include("docs/examples/dates-and-parents/reconstruct.jl")
fit = DatesAndParents.run_fit()
display(move_diagnostics(fit))
draws = DatesAndParents.records(fit)
q = DatesAndParents.case_summary(draws, 7)
q.delay
first(q.origins, 5)
```

The fit uses four different starting trees, dates and clock rates.
The clock has a Gamma prior with shape 2 and mean 0.0001 per day.
The schedule makes individual date moves, redraws one parent, proposes
a change to a pair of dates, tries reversing a transmission and proposes
a change to a subtree with and without a time shift. A subtree consists
of one case and all its descendants. Each change must account for
the sequence evidence. The last update changes the clock.

The short default illustrates the workflow. For a comparison, inspect
[agreement between chains](diagnostics.md) for the clock, dates, sources
and total number of introductions. Use a whole retained tree for a
cluster question. Choosing each person's most likely parent separately
can give an impossible combination.

### What if only some specimens have usable sequences?

Keep all 30 acquisition windows and allow everyone to transmit. For
example, suppose only the specimens from cases 1 through 10 yielded
usable sequences. Continue in the same Julia session.

```julia
partial = DatesAndParents.run_fit(sequenced=1:10)
records = DatesAndParents.records(partial)
DatesAndParents.case_summary(records, 19)
```

Case 19 can still be a source. Compare its proposed parents and dates
across chains as well as between fits. Changing which people have
sequences changes the evidence, even at the same percentage sequenced.

This comparison assumes the absence of a sequence carries no further
information about the history once we know the recorded observations.
For example, if success depends on unobserved time since infection,
the probability of a usable sequence may need its own
[observation model](surveillance.md).

With just **one sequence** and the stationary JC69 model, every base
has probability one quarter on its own. The genetic likelihood then
has the same value for every permitted history and clock rate. You can
check that fit against the [exact distribution of introductions](tempering.md#An-exact-count-at-weight-zero).

## Run the R analysis

Use R 3.6 or newer with `outbreaker2` 1.1.4 and `ape`. Run these commands from
`docs/examples/dates-and-parents`. The [input script](../examples/dates-and-parents/inputs.R)
applies the same permutation using seed 805828. Before fitting, the R
script verifies that the observation days and every alignment pattern
count agree with the files read by Julia.

```r
source("compare.R")
imports <- screen_imports()
which(imports)
moves <- custom_moves(t_inf=joint_days)
draws <- compare(imports, moves=moves)
prop.table(table(draws$parent[draws$id == 7]))
```

The [comparison script](../examples/dates-and-parents/compare.R) screens
once with seed 40401, 5,000 screening iterations and an outlier
threshold of 5. It disables moves that can exchange an introduction
and a local case. Each of the four chains starts with a different tree
and rate. The [prior for the mutation probability](https://github.com/cran/outbreaker2/blob/1.1.4/src/priors.cpp#L39-L48)
is exponential with rate 10, restricted by the likelihood to valid
probabilities. Run 15,000 iterations, discard the first 3,000 and retain
every tenth. A parent code of zero in either result denotes an outside
introduction. A value fixed by screening will have no variation across
chains. Report it as fixed.

The preliminary screen gives a working classification. We treat these
labels as fixed assumptions in the comparison. It selected cases
**6, 19 and 23** in our run. Consider case 19,
sampled on day 3. The next earliest sample was on day 5. On the R
calendar, the latest possible acquisition for case 19 and the earliest
for any potential source are both day 2. An internal link requires at
least one day between infections. Case 19 must therefore be an
introduction under those rules. The continuous windows in Julia allow
two acquisitions on the same day, in a specific order.

## How R updates dates and links together

Suppose we are uncertain who infected case 7. A proposed infection day
can be impossible with the current parent and quite plausible with
another. We want to give that day a chance. We can do so by averaging
over parents before choosing a date.

The [extra R script](../examples/dates-and-parents/joint.R) supplies
a date update through the [custom moves interface](https://github.com/cran/outbreaker2/blob/1.1.4/R/custom_moves.R).
It takes these steps.

1. Choose one case at random. Pick a second case sampled within two
   days if possible, otherwise pick any other case. This selection
   uses only the observed dates, so changing the infection dates
   cannot change the selection rule.
2. Try all nine combinations of the two infection days. Hold the other
   dates, the introduction labels and the mutation probability fixed.
3. For each calendar, add up the possible parents' weights for **every**
   local case. Multiply those sums across cases. A calendar without
   a possible parent for even one local case has zero weight.
4. Choose one calendar in proportion to its weight. Draw a parent
   for every local case under this calendar, in proportion to that
   parent's contribution. The next update sees a complete tree.

This is a **Gibbs update**. It draws from the conditional distribution
of those two dates and all local parents, given the rest. It can move
a transmission earlier or later and change its direction in the same
step. Other updates in the R package remain available.

!!! note "Why does adding the parent weights work here?"
    Suppose person ``j`` could infect person ``i``. Let ``d_{ij}``
    count sequence differences, ``t_i`` the infection day and ``w`` the
    probability mass function for the generation interval. Set ``w``
    to zero unless the parent was infected strictly earlier. For each
    possible calendar ``t``, case ``i``'s weight for ``j`` is

    ```math
    b_{ij}(t) = w(t_i-t_j)
       \left(\frac{\mu}{1-\mu}\right)^{d_{ij}}.
    ```

    Every proposed parent contributes the same additional factor
    ``(1-\mu)^{10000}``, which cancels. The likelihood of the collection
    delays is constant on all nine calendars. All cases have sequences,
    each local link spans one generation and the model has no extra
    contact evidence. The recipient can be sampled before the parent. Choosing a strictly earlier parent for every
    local case makes cycles impossible. So the sum over trees becomes
    ``\prod_{i\ \mathrm{local}}\sum_j b_{ij}(t)``. We check this
    calculation by enumerating every feasible tree on four cases.

    The same simplification would fail for the Julia model here.
    Each parent choice can change the genetic evidence for several
    samples on a shared genealogy.

!!! note "Why supply a time update in R?"
    We checked the [built-in date sweep in outbreaker2 1.1.4](https://github.com/cran/outbreaker2/blob/1.1.4/src/moves.cpp#L321-L368)
    on a small example. It scores a proposal with any earlier changes
    in the current sweep, but compares it with the dates at the start
    of the sweep. This matters when two dates affect the same likelihood
    term.

    Take sample days 3 and 4, delays 1 to 3 with equal probability,
    and a fixed link from the first case to the second. Give generation
    intervals of 1, 2 and 3 days relative weights 1, 2 and 4.
    The possible pairs of infection days are (0,1), (0,2), (0,3),
    (1,2), (1,3) and (2,3). Their probabilities are proportional to
    1, 2, 4, 1, 2 and 1. If we start with those probabilities, one correct
    sweep must leave them unchanged. This is **stationarity**.

    Consider a sweep starting from (1,2). An accepted move to (0,2)
    raises the weight from 1 to 2. A proposal to (0,1) now has weight 1.
    Its acceptance probability should be 1/2. Comparing it with (1,2)
    gives 1 instead. The two proposals each have probability 1/2, so
    the chance of the whole change rises from 1/8 to 1/4. Summing over
    all six starting states, the chance of (0,1) after a sweep changes
    from 1/11 to 9/88. We reproduced the one-sweep probabilities in
    5,000 calls from each starting pair. The largest difference between
    predicted and observed probabilities was below 0.02.
    The example above replaces this update for the posterior draws.
    The preliminary screen still serves only to pick
    the cases we treat as introductions.

## Open the validation file

The [validation table](../examples/dates-and-parents/validation.csv) contains
the simulated acquisition day and parent for every case. The original
variable is named `onset`. In the [original simulator](https://github.com/cran/outbreaker/blob/1.1-8/R/simOutbreak.R#L355-L398)
it is assigned when infection occurs. That use is specific to this
simulation. In a patient record, onset usually refers to symptoms.

```julia
check = DatesAndParents.check_reconstruction(draws)
using Statistics
combine(groupby(check, :introduction), nrow, :support => mean,
        :day_support => mean, :error_days => mean)
(mean(check.day_support), mean(check.error_days))
```

The R function `compare` also prints averages separately for the
introductions and the local cases. For the two date summaries across
all cases, use the R draws and the same validation file. The file
orders the cases by their new identifiers.

```r
truth <- read.csv("validation.csv")
mean(draws$day == truth$first_day[draws$id])
predicted <- tapply(draws$day, draws$id, mean)
mean(abs(predicted - truth$first_day))
```

Read a row's `support` as the fraction of draws that assign the
simulated parent. For `day_support`, round the continuous Julia dates
to the nearest day **only for this comparison**. The column `error_days`
is the absolute difference between the mean estimated date and the
simulated acquisition day. The R analysis already has integer dates.
Its screening step fixes the introduction decisions. The corresponding
Julia probabilities are estimated from the draws. Compare local links
separately from those decisions.

With no information beyond an equally likely one-, two- or three-day
delay, predict collection day minus two. That gives a mean absolute
error of **17/30 days** here. All 30 true days lie in the allowed range
by construction. The more demanding questions are how probability is
distributed inside the range and how often a common sequence leaves
several parents plausible.

## What did the reconstructions recover?

We opened the validation file after fitting. The comparison uses the
same 30 cases. The simulated data favour some of the assumptions
in the R analysis. In particular, the sequence represents the time of
infection in the simulation. The Julia analysis treats it as a sample
at collection. R also has the simulated generation interval distribution
and fixes the introduction labels after screening. Here the screening
happened to identify all three introductions correctly. This limits
the possible trees even for the 27 local cases. One such outbreak
cannot tell us which package or sampler would perform better in
another study.

For the table below we used the R run shown above. To check the same
diagnostics for both programs, save its draws in the example folder.

```r
dir.create("output", showWarnings=FALSE)
write.csv(draws, "output/draws.csv", row.names=FALSE)
```

In Julia, replace the short fit with this longer run when you are
ready to check the numbers.

```julia
fit = DatesAndParents.run_fit(seed=484, warmup=20_000, sweeps=100_000, every=20)
draws = DatesAndParents.records(fit)
```

| Question for these records | Pathogen | outbreaker2 with joint updates |
|:--|--:|--:|
| Probability assigned to the true parent, averaged over 27 local cases | 53.1% | 89.4% |
| Probability of an outside source, averaged over three actual introductions | 98.3% | Fixed at 100% by screening |
| Probability assigned to the actual infection day, averaged over 30 cases | 37.9% | 54.8% |
| Average absolute difference between an estimated mean date and the actual date | 0.65 days | 0.39 days |

The first row measures how much probability each analysis placed on
the true parent. To measure how often choosing the most likely parent
would give the right answer, we would instead count how often that parent
was correct. The last row is worth comparing with the simple prediction
of collection day minus two. That had an error of 0.57 days here.

To check the genetic calculation **without changing the model**,
export the Julia trees and [score them in phangorn](genetics.md#Check-a-30-case-genealogy-in-R).
That comparison uses exactly the same branches, clock and sites.

### How much did fixing the introductions matter?

Look at the Julia trees with **exactly** the same introductions as the
R screen. Each tree has one row per case. We keep all 30 rows together
or discard them together. Filtering individual rows could mix assignments
from incompatible trees.

```julia
using CSV, DataFrames
include("docs/examples/dates-and-parents/link_check.jl")
result = LinkCheck.compare(draws; screened=[6,19,23])
result.matched_per_chain
(result.support, result.matched, result.change_mcse)
r_draws = CSV.read("docs/examples/dates-and-parents/output/draws.csv", DataFrame)
LinkCheck.compare(r_draws; screened=[6,19,23])
```

In Julia **19,004 of 20,000** trees matched the screen. Among those
trees the mean probability assigned to the true local parent was
53.23%, up from 53.08%. The change was **0.15 percentage points**,
with a Monte Carlo standard error of about 0.023 points. Fixing these
labels explains little of the difference here. The generation interval,
when a sequence represents the case and how its changes are modelled
still differ. The comparison cannot separate their effects.

The [calculation](../examples/dates-and-parents/link_check.jl) also
gives diagnostics for the mean over local cases using all trees. To
estimate the error in the change, we use the same draws for both answers.
If very few trees agree with a screen, this comparison can be unreliable.
Check the count in each chain.

### A confident answer can still be wrong

Case 10 infected case 7. **Both analyses favoured case 18.** The R fit
assigned case 18 about 87% probability and case 10 about 13%. Julia
gave them 34% and 29%, with more support for other possibilities.
Remember that all three sequences were identical.

For these four probabilities, the estimated [Monte Carlo standard
errors](diagnostics.md) were about half a percentage point each.

!!! note "Precision of the average over local cases"
    We used four chains per analysis. Julia used `seed=484`,
    `warmup=20_000`, `sweeps=100_000` and `every=20`, giving 5,000
    saved trees per chain. The sampling portion took about 19 minutes
    in total with one Julia thread and one BLAS thread on our machine.
    The R run above gave 1,200 trees per chain.

    For the average probability assigned to the true local parent,
    [R̂](diagnostics.md) was 1.0003 in Julia and 1.0008 in R. This
    statistic compares variation across and within chains. The bulk
    effective sample sizes were about 6,060 and 1,399, estimates of
    how many independent draws would give similar information.
    Monte Carlo errors were about 0.13 percentage points for both
    averages. Individual dates still need their own checks. In R the
    dates of cases 12 and 18 had R̂ values of 1.012 and 1.0101,
    slightly above the 1.01 warning level.

### Does a longer run fix the surprising link?

Repeat the R fit with fresh seeds. Keep the same screened introductions
and the same observations. This changes how long we sample and how
often we save draws.

```r
fresh <- compare(imports, moves=moves, seed=40405L,
                 burn=9000L, n=45000L, every=15L)
prop.table(table(fresh$parent[fresh$id == 7]))
```

The longer run kept 2,400 trees from each of four chains. Average
support for the true local parent was **89.33%**, compared with 89.37%
above. The probability assigned to the true infection day was 54.82%,
compared with 54.80%. For case 7 the fit still favoured the wrong person,
with 86.5% for case 18 and 13.5% for case 10.

For average support for the true local parent, the Monte Carlo
standard error was about 0.08 percentage points. All 57 quantities
with an estimable R̂ were below 1.01, including the two individual
dates flagged earlier. The screen fixes the introduction labels, so
they have no variation to check.

Longer runs can narrow the error in a calculated probability. They
cannot supply information missing from a study. Here the three
sequences are identical and the model assumes a particular distribution
of times from one infection to the next along a transmission link.

## Does the assumed common ancestor matter?

In the main Julia run, we started with one, five, three and one
introductions. Every saved tree after warmup had three introductions.
Some cases changed between a local and an outside source, even though
the count stayed the same. A constant count leaves R̂ undefined.

We checked how readily the sampler could leave three introductions.
In 100 saved trees per chain we considered replacing the parent of
one randomly chosen case given the dates, clock, sequences and all
other links. The chance of changing the count was below one in a
million in every tree. This check describes one update. It cannot
tell us how much probability lies in other parts of the posterior.

We then changed one assumption at a time. Each comparison used
15,000 warmup and 60,000 production sweeps per chain, retaining every
fifteenth sweep.

- **More pressure from outside.** With `outside=0.05` and `seed=715`
  we again saw three introductions in every saved tree. Average
  support for the true local parent was 53.0%, close to 53.1%.
- **A more recent common ancestor.** With `root=-4.0` and `seed=1607`
  two chains retained one introduction throughout and two retained
  three. The first pair estimated a faster clock. R̂ was 1.57 for
  the clock and 2.83 for the average probability of outside infection
  among the three true introductions. The average over the 27 local
  cases had a less worrying R̂ of 1.008. That could hide the problem.
  The numbers of trees matching the R screen were 0, 3,922, 3,908 and
  0 in chains 1 to 4. Half the chains never contributed to the
  conditional comparison. We would withhold pooled estimates here.

You can see the problem even without a validation file. In Julia,
look at the counts and the clock in each chain. Reuse `draws` from
one fit above.

```julia
using Statistics
by_tree = combine(groupby(draws, [:chain, :sweep]),
                  :parent => (x -> count(iszero, x)) => :introductions,
                  :clock => first => :clock)
combine(groupby(by_tree, :chain),
        :introductions => extrema => :observed_range,
        :clock => mean => :average_clock)
```

### What to change next

The next chapter [changes two sources and the clock together](introductions.md).
It asks whether this proposal lets the chains leave their starting
explanation. Other useful checks look at the modelling assumptions.

- Try a different screening threshold in R. Keep the screened set for
  each run alongside its results. Which links depend on a case being
  labelled an introduction?
- In Julia try `DatesAndParents.run_fit(outside=0.05)`. A larger rate
  increases the plausibility of introductions. Vary `root` separately
  to see how assumptions about ancestry affect those links.
- If you know who shared a room or a household, encode a plausible
  difference in contact rates. Assess the change in uncertainty about
  sources. A contact is a possible route. Transmission along that route
  is a separate question.
