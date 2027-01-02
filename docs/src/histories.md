# States, rates and histories

Two people share a room for four days. B is already infectious at entry.
A can acquire infection from B or from outside the room. After recovery,
A can acquire infection again. We will describe one possible history,
check its likelihood by hand, then simulate new ones.

## Name each change

A **state** describes one person's condition. A **transition** is a
possible change. Write each transition as a row and column in a table.
The row names the state before the change. The column names the state
afterwards. Put the rate of the change in the corresponding cell.

In our room, each susceptible person faces a rate of 0.2 per day from
outside plus 0.4 per day if their roommate is infectious. Each infectious
person recovers at rate 0.5 per day.

```@example room
using Pathogen, StableRNGs, DataFrames

function acquire(parameters, population, person, states, period)
    others = count(i -> i != person && states[i] === :I, eachindex(states))
    return parameters.spark + parameters.contact * others
end

recover(parameters, population, person, states, period) = parameters.recovery
disease = DiseaseProcess(:S, :I; infectious=[:I])
disease[:S, :I] = Acquisition(acquire)
disease[:I, :S] = recover
p = (spark=0.2, contact=0.4, recovery=0.5)
```

`SIS(acquire, recover)` describes the same process. If two causes have
identical start and end states, use a third index to label each cause,
for example `disease[:S, :I, :household]`.
If several exits are possible they compete.
A state with no exits is **absorbing**, so a person who enters it stays
there for the rest of follow-up. See [more presets](decisions.md) and
[a four-state illness with two severity branches](../examples/progression/progression.ipynb).

An **episode** begins on a transition marked with `Acquisition`. In SEIR
this is the change from S to E. The person can be a source only after
entering one of the graph's `infectious` states. The episode can include
other stages, for example a latent period while in E.

Changing the rate keeps the role of the transition. For instance,
after `d = SIS(0.5, 0.5)` and `d[:S, :I] = 0.6`, every S to I change
still starts an episode. For a person who enters susceptible, the chance
of having acquired infection by day one is `1 - exp(-0.6)`, about 45%.
The chance of being infectious on day one is lower, about 36%, because
some people recover before then.

By default `episode_states` includes acquisition destinations, infectious
states and their precursors reached by tracing backwards without crossing
an acquisition. Under the standard SEIR graph an initially exposed person
has an **entry episode**. An initially recovered person has none. Specify
`episode_states` yourself to include later stages such as convalescence
when appropriate for [sampling sequences](genetics.md).

## Record a particular history

An **event** is one occurrence of a transition. Give it an identifier
unique within this history, a roster index, the state change and a time.
The time unit throughout this example is one day.

```@example room
people = Population(DataFrame(name=["A", "B"]))
initial = [:S, :I]
window = (0.0, 4.0)
model = ILM(people, disease; initial, window)
h = History(model, [
    Event(11, 1, :S => :I, 1.0),
    Event(12, 1, :I => :S, 1.5),
    Event(13, 2, :I => :S, 3.0),
    Event(14, 1, :S => :I, 3.25)
])
collect(events_for(h, 1))
```

`History` orders events by time and checks that each change is legal.
The initial states apply at time zero and the window includes its right
endpoint. Use distinct event times across the roster. For uncertain
order on a rounded date, use [an interval](surveillance.md) for the
unobserved event. When conditioning on a first event with known
event order, `History(model, events; ties=:course)` processes exposure,
onset and removal in that order for a one-pass disease course. With
zero latency, exposure and onset share one date. Swapping the order
in which you declare the rates leaves this progression unchanged. Within
a stage we use roster order. An earlier person in that order can therefore
be a source for a later person if they are already infectious when the
later acquisition is processed. For courses without this single progression,
the convention is declared transition order, then roster order.

```@example room
@assert state_at(h, 1, 1.5; side=:left) == :I
@assert state_at(h, 1, 1.5) == :S
@assert length(collect(acquisitions(h, 1))) == 2
revised = retime(h, 12, 1.8)
(state_counts(h, 1.6), state_counts(revised, 1.6))
```

The default state query includes any jump at the given time. `retime`
preserves event 12's identity and checks its new position. Other histories
can reuse an identifier for a different event. Compare **the first acquisition
during follow-up** across draws by person and order, never by this identifier.

## Check a likelihood by hand

A **rate** measures how frequently a change occurs per unit of time,
given the present conditions. This model uses the total acquisition rate
without identifying a source. The three parameters are fixed here.

```@example room
problem = InferenceProblem(model; parameters=p)
state = EpidemicState(h)
score = loglikelihood(problem, state)
```

A **likelihood** describes how well specific parameters explain the
data. For a fully known path, each jump contributes the logarithm of
its rate. For each interval, subtract its duration times the total
rate of **all possible exits**. This second term accounts for the
evidence that nothing else happened during that interval.

| Days | States of A, B | Total rate | Contribution to integrated rate |
|:--|:--|--:|--:|
| 0 to 1 | S, I | 1.1 | 1.1 |
| 1 to 1.5 | I, I | 1.0 | 0.5 |
| 1.5 to 3 | S, I | 1.1 | 1.65 |
| 3 to 3.25 | S, S | 0.4 | 0.1 |
| 3.25 to 4 | I, S | 1.1 | 0.825 |

```@example room
hand = sum(log, [0.6, 0.5, 0.5, 0.2]) - 4.175
@assert score ≈ hand
empty_path = History(model)
@assert loglikelihood(problem, EpidemicState(empty_path)) ≈ -4 * 1.1
hand
```

The final 0.825 includes time when B could have acquired another
infection. An event at zero rate has log density `-Inf`. An empty
history still carries evidence under fixed follow-up. The setting
`conditioning=:first_event` [changes the endpoints](migration.md).
For another check, count [susceptible exposure time in an SIR outbreak](likelihood.md).

## Simulate from the same rates

```@example room
rng = StableRNG(62)
sim = simulate!(rng, Simulation(model, p))
collect(sim.history)
```

The simulator uses [Gillespie's direct method](https://www.sciencedirect.com/science/article/pii/0021999176900413).
It draws an exponential waiting time at the total rate and chooses the
next jump in proportion to its contribution. A scheduled change before
that jump restarts the calculation. At zero total rate, the simulator
advances to the next change or the end of follow-up.

- Supply a scalar, vector in roster order or callback per transition.
  Rates must be finite and nonnegative. Treat all inputs as read-only.
- The model assumes constant rates between events and declared changes.
  Period 1 starts at entry. Each declared change starts a new period.
  A continuous function of time or time spent in a state needs a different
  specification. Describe any approximation explicitly.
- `simulate!(sim; nmax=100_000)` sets a safety limit on jumps across the
  population. Exceeding it raises an error. The [inference bound](trajectories.md)
  with the same spelling changes the fitted distribution.
- To continue, create a model with the same graph and entry conditions
  and a later endpoint. Call `simulate!` on a new simulation with
  `from=sim`. The earlier history and links must have positive support
  in the extended model. The safety limit includes the earlier jumps.

## Change a rate on a calendar date

Suppose the study starts on 1 January. From 3 January onward, contact
between the roommates contributes half as much. Outside exposure and
recovery stay the same. Convert the date to elapsed days once. The
`period` argument tells the rate function which multiplier to use.

```@example room
using Dates

entry = Date(2026, 1, 1)
effective = Date(2026, 1, 3)
change_day = Dates.value(effective - entry)

function changed_contact(p, population, person, states, period)
    multiplier = (1.0, 0.5)[period]
    return p.spark + multiplier * p.contact * count(==(:I), states)
end

revised = ILM(people, SIS(changed_contact, recover);
              initial, window, changes=[change_day])
study = InferenceProblem(revised; parameters=p)
quiet = loglikelihood(study, EpidemicState(History(revised)))
@assert quiet ≈ -2 * 1.1 - 2 * 0.9
original = loglikelihood(problem, EpidemicState(empty_path))
(original=exp(original), revised=exp(quiet))
```

The probability of **no events in four days**, including no recovery
of B, rises from 1.23% to 1.83%. While A remains susceptible and B
infectious, the total exit rate falls from 1.1 to 0.9 per day after
two days.

What if A acquires infection exactly at the change? The wait up to
that instant uses the old rates. The jump uses the new acquisition
rate of 0.4. Both people are then infectious, with a combined recovery
rate of 1.0 for the remaining two days.

```@example room
boundary = History(revised, [Event(1, :S => :I, change_day)])
at_change = loglikelihood(study, EpidemicState(boundary))
@assert at_change ≈ -2 * 1.1 + log(0.4) - 2 * 1.0
at_change
```

List change times in strictly increasing order, after the start and
before the end of follow-up. For two changes, use three multipliers.
Declare every time the rate can change between events so that simulation
and likelihood evaluation split the waiting time at the same dates.

## Ask who infected A

Here we know the individual contributions to the total hazard. Write
them explicitly to recover possible parents of each acquisition.

```@example room
pair = [0.0 0.4; 0.4 0.0]
by_source = SIS(SourceRates(p.spark, pair), p.recovery)
decomposed = ILM(people, by_source; initial, window)
weights = source_probabilities(decomposed, h)
@assert weights[EpisodeID(1, 11)][EpisodeID(2, 0)] ≈ 2/3
@assert weights[EpisodeID(1, 14)][nothing] == 1
links = sample_sources(rng, decomposed, h)
```

A `Transmission` joins a child `EpisodeID(person, acquisition_id)` to a
source episode or `nothing` for an external origin. Zero as the acquisition
identifier denotes an entry episode. B is a possible source only for
A's first infection. At that time B accounts for 0.4 of 0.6 per day.
The pair matrix uses `pair[source, recipient]`.

```@example room
joint = TNILM(people, by_source; initial, window)
linked = EpidemicState(h; transmissions=links)
combined = logtarget(InferenceProblem(joint), linked; components=true)
@assert combined.components.epidemic ≈ score
(combined.components.epidemic, combined.components.source, combined.value)
```

The joint score adds the log probability of the sampled parents once.
Summing the densities over assignments gives the marginal density when
the source probabilities normalize. `TransmissionNetworkPrior` weights each origin before
normalization. If every positive-rate origin has zero weight, the acquisition
has no supported source. Simulation retries under that restriction. Fitting
uses the restriction as evidence while retaining the epidemic density. A
study that selects outbreaks based on their networks needs a likelihood
for that selection.

For a whole chain such as A₁ → B₁ → A₂, inspect links **together** in
each draw. `TransmissionNetwork(h, links)` gives a person-level view
when each person has at most one episode, including entry. Here A has two,
so use the episode links. See the [attribution notebook](../examples/attribution/attribution.ipynb)
for estimated probabilities, [rate computation](computation.md) for
larger populations and [surveillance](surveillance.md) for partly
observed histories.

## Can the most frequent links form an impossible outbreak?

Imagine three people with at most one infection each. Three histories
are equally plausible. Arrows run from source to recipient.

| Introduced case | Subsequent transmissions |
|:--|:--|
| 1 | 1 → 2 → 3 |
| 2 | 2 → 3 → 1 |
| 3 | 3 → 1 → 2 |

Each of the links 1 → 2, 2 → 3 and 3 → 1 occurs twice.
How often do they occur together?

```@example routes
using Pathogen
function route(a, b, c)
    net = TransmissionNetwork(3)
    net.external[a] = true
    net.internal[a,b] = true
    net.internal[b,c] = true
    net
end
draws = [route(1,2,3), route(2,3,1), route(3,1,2)]
frequencies = link_frequencies(draws)
cycle(x) = x.internal[1,2] && x.internal[2,3] && x.internal[3,1]
@assert count(cycle, draws) == 0 # hide
(individual_link=frequencies.internal[1,2], all_three=count(cycle, draws))
```

**Never.** Choosing the most frequent parent for each person separately
would give a directed cycle. No one could be first. To ask whether three people
belong to the same cluster, follow complete networks from the fit.

A return to the **same person** can be perfectly valid when reinfection
is possible. In A₁ → B₁ → A₂, the last link reaches a new episode.
Use [`timelineplot`](@ref) to follow the episodes of a particular history.
