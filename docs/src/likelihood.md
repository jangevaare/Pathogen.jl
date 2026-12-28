# Check an SIR likelihood by hand

Suppose four people are under complete follow-up for six days. Person 1
is already infectious at the start. People 2 and 3 acquire infection on
days 1 and 2. The first three people leave the infectious state on days
3, 4 and 6. Person 4 stays susceptible. All infectious people contribute
the same rate ``\beta`` to each susceptible person. Each susceptible
person also has outside rate ``\epsilon``. Recovery occurs at rate
``\gamma`` per infectious person.

```@raw html
<div class="pg-lab" data-activity="exposure"></div>
```

**Person-time** measures how long people are exposed to the possibility
of an event. We have 9 susceptible person-days and 10 infectious
person-days. Each infectious and susceptible pair contributes to the
transmission pressure for as long as both qualify. Across the five
intervals, the numbers of such pairs are 3, 4, 3, 2 and 1. The last
interval lasts two days. That gives 14 pair-days.

The two infection rates just before those jumps are ``\beta+\epsilon``
and ``2\beta+\epsilon``. Three removals contribute ``3\log\gamma``.
The log likelihood including the time spent waiting for events is

```math
\log(\beta+\epsilon) + \log(2\beta+\epsilon) + 3\log\gamma
-14\beta-9\epsilon-10\gamma.
```

Notice the fourth person. Even with no recorded event, this person
contributes six susceptible days and ten pair-days. Removing them from
the roster changes the fitted model.

## Set up the data

Set the weight for every pair of distinct people to one. Each entry
of the pair matrix describes who could contribute to whose rate.
We have no observed transmission links. The `ILM` model sums over the
possible parents at each acquisition.

```@example known
using Pathogen, LinearAlgebra, DataFrames
pop = Population(DataFrame(id=1:4))
W = ones(4, 4) - I
disease = SIR(SourceRates(0.1, 0.2 * W), 0.5)
model = ILM(pop, disease; initial=[:I, :S, :S, :S], window=(0, 6))
history = History(model, [
    Event(1, 2, :S => :I, 1), Event(2, 3, :S => :I, 2),
    Event(3, 1, :I => :R, 3),   Event(4, 2, :I => :R, 4),
    Event(5, 3, :I => :R, 6)
])
loglikelihood(InferenceProblem(model), EpidemicState(history))
```

## Check rates and support

The [Julia script](../examples/likelihood/sir.jl) varies the three rates
over eight combinations, including zero outside pressure. It checks the
log likelihood against the expression above to within ``10^{-10}``.

```@example known
include("docs/examples/likelihood/sir.jl")
KnownHistory.compare()
```

The example starts the clock with the first infectious person and ends
at the final removal. It uses the full interval for the susceptible people
and includes the recovery density for person 1. Extending follow-up,
conditioning on the first **finite** follow-up event, scoring a particular
network or changing the infectious-period distribution would change this
calculation. See [how to choose the time window](histories.md).

A probability of infection during a day, a rate per susceptible day and a
probability conditional on the infection of a particular recipient are
three different quantities. In a model with constant rate ``h`` over a
day, the chance of at least one event is ``1-\exp(-h)``. That conversion
depends on the rate staying constant until the first event.
