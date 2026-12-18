# Starting and sampling hidden trajectories

Use `GuidedStart()` when exact dates, tests, reports, or samples make it hard to simulate a supported starting history. Use `ConditionalPath()` to update a person's full trajectory during inference. A single update can insert, remove, retime, or change the transition labels of events, including several infections of the same person.

## Start from observations

Twenty initially susceptible people follow independent SIS processes in this example. The endpoint tests are perfect and eight specified people test positive. A forward simulation has about one chance in 720,000 of reproducing that exact set of results on any one attempt.

```julia
using Pathogen, Random

rng = MersenneTwister(52)
graph = DiseaseGraph(:SIS)
population = Population(DataFrame(id=1:20))
T = log(4.0)
model = EpidemicModel(ILM, graph, population, fill(:S, 20), (0.0, T),
                      (acquire=0.5, recover=0.5))
visits = VisitSchedule([(i, T) for i in 1:20])
results = [i <= 8 for i in 1:20]
fit = MCMC(model, visits, results)
start!(rng, fit, 4; initializer=GuidedStart())
iterate!(fit, 200; moves=(ConditionalPath(),))
rows = history_draws(fit, 1; burnin=50)
```

`MCMC` treats every person as hidden by default. Pass `hidden` to select which paths can change. With guided initialization, the supplied `history` provides the other people's fixed paths. For individuals with partially known paths, leave them in `hidden` and pass `constraints` to `MCMC`. For example, `EventWindow(3, :acquire, 1.25)` pins person 3's first acquisition at time 1.25. `EventWindow(3, :recover, 1.5, 2.5; occurrence=2)` requires their second recovery in the stated interval.

Guided starts draw paths using the graph, local exposure, visit probabilities, and event windows. An imperfect negative test can have positive likelihood during infection. When a required path has no incoming hazard, the initializer can revise upstream hidden paths, including paths that require further sources. It uses the specified rates throughout, so zero external hazard still requires an eligible infectious source. It uses report dates to guide onset times and weights provisional paths by local report likelihoods, including silence during coverage. Reporting callbacks can depend on unfinished paths. The initializer checks those on the complete roster. A rate callback that reads the whole population can require another person's path first, so the search tries different construction orders. For initialization, extra opportunities for rare jumps are weighted by the interval length so refining the time partition does not inflate expected path lengths. The complete start is scored with the fitted model, including retained sources and any genetic evidence.

Each chain uses an independent random stream. A guided start draws parameters from their priors with the default `disperse=true`. Forward simulation and supplied histories use the values from `MCMC` by default. Supply `parameters` to `start!` to override them, or use `GuidedStart(disperse=false)` to use the starting values from `MCMC`. By default one conditional refinement pass over the hidden roster takes place before saving the starting row. Choose a posterior burn-in appropriate to the fitted chains. If initialization fails, the error distinguishes a provable conflict from exhausting the search and identifies the observed person or event where possible. `attempts` sets the overall search limit and `GuidedStart(backtracks=...)` sets the limit for upstream revisions per attempt. The default `initializer=:auto` selects guided search when there is an exact event date for a hidden person and no starting history. Otherwise it uses `:simulation`, which simulates forward or validates a supplied complete starting history.

## Conditional trajectory updates

A sweep with one `ConditionalPath()` attempts one uniformly selected hidden person. Use `ConditionalPath(i)` for a fixed hidden index, or assign several path updates per sweep when the hidden roster is large. These updates can fit alongside time, source, and parameter moves. `ResamplePath()` is the forward simulation proposal with a Metropolis correction and provides a simpler comparison.

Each conditional update holds the other paths fixed. Between their jumps and declared rate changes, the selected person's exit rates and the effects of each of their possible states on others are constant. If a never-infected bystander would have faced a higher hazard while the selected person was infectious, the update gives that span less weight. At a fixed acquisition, the update weights each possible preceding state by the rate of that acquisition. Rate changes take effect at the stated time. A visit sees the state after a jump at the same date.

With declared local hazards and sparse support, only jumps of potential donors and recipients need to split the focal path. Another donor outside that group can still compete at a recipient’s acquisition. The sampler updates that donor’s state before computing the jump rate. General callbacks use every other jump.

The trajectory sampler adds virtual jumps to the current path. Within a constant-rate interval, let `q[s]` be the selected person's exit rate from state `s`, and choose `Ω` above all positive exit rates in the interval. The conditional virtual jumps form a Poisson process of rate `Ω - q[s]` while the person is in `s`. At an opportunity on this random time grid, each possible transition carries its marked rate divided by `Ω`. Staying in the same state has weight `1 - q[s]/Ω`. As well as the weights at fixed jumps and visits, each sojourn of length `Δ` carries the survival weight `exp(-h_others[s] * Δ)` from the other people. A forward filter and backward draw use all these weights. The draw distinguishes parallel transition labels and can use a grid opportunity for a real jump or leave it virtual. Exact event constraints use prescribed jump times, and ordinal windows count occurrences of the specified marks.

This is an auxiliary-variable Gibbs update for fixed follow-up with scheduled test evidence and an unrestricted jump count, including a TNILM whose source weights allow a valid assignment at every supported acquisition. Successive trajectory draws can be dependent. Extra factors, such as report or callback likelihoods, finite jump bounds, source support restrictions, and sequence likelihoods, enter a Metropolis correction. The proposal kernel is reversible for the epidemic, visit, and hard constraints it uses, so those factors cancel from the ratio. Modeling a non-legacy sequence sample requires an active episode at the sample date, included as an additional hard state constraint. A PhyloILM proposes new episode links using epidemic source probabilities and corrects for the genetic likelihood of the resulting dated tree. This permits inserting or removing unsampled intermediaries while keeping the associated sequence observations.

Conditional paths require fixed follow-up, piecewise-constant rates and distinct event times. `ConditionalPath(max_grid=100000)` guards against excessive work on the auxiliary grid. Exceeding it stops the run. This differs from `MCMC(...; nmax=k)`, which explicitly truncates the fitted support to at most `k` events per hidden person. The first-jump convention keeps the same transitions and uses date moves instead. A path update can become ineffective when support requires several people to change together, particularly when there is no external pressure. Check mixing on infection occurrence, event counts, dates, and links as well as parameters. For the time and transmission moves that can complement these updates, see [Event-time and transmission moves](operators.md). For the auxiliary-variable construction, see [Rao and Teh, 2013](https://www.jmlr.org/papers/v14/rao13a.html).
