# Extend an analysis

Four residents of fictional Cedar Court are followed for six days after one
resident is known to be infectious at entry. The study records a single
pooled screening result for all four residents on each of days 2, 4 and 6.
Were at least two residents infectious at the same time between the first
two checks?

The [complete script](../examples/extensions/extensions.jl) simulates an
outbreak and its screening records. It fits a susceptible–infectious–recovered
model to those records using fixed rates and the known entry states. Run it
from the repository root using the [documentation environment](examples.md).

```sh
julia --project=docs docs/examples/extensions/extensions.jl
```

## Add a pooled observation law

On a screening day, let `k` be the number of infectious residents.
The model gives each infectious resident a 70% chance to contribute a
detectable signal and the pool a 3% chance of a false signal.
These chances act independently. A negative pool needs all signals to be
absent, so its probability is `0.97 * 0.30^k`. We use these fixed values
for the illustration and assume independent screening errors across days
given the outbreak history.

The generator draws a Boolean (true or false) for each scheduled day.
The scorer uses the
same probability for each day and adds the log probabilities of the
recorded Booleans. A record with the wrong number or type of results
has score `-Inf`.

```julia
function pooled_screen(days)
    negative_probability(history, day) = 0.97 * 0.30^state_counts(history, day)[:I]
    generate(rng, history, _) =
        map(day -> rand(rng) >= negative_probability(history, day), days)
    function score(history, data, _)
        data isa Tuple && length(data) == length(days) && all(x -> x isa Bool, data) ||
            return -Inf
        return sum(zip(days, data)) do (day, positive)
            p_negative = negative_probability(history, day)
            positive ? log1p(-p_negative) : log(p_negative)
        end
    end
    return CallbackObservation(generate, score)
end
```

The script attaches the law to the model and calls `observe(rng, simulation)`
to generate the records. It checks that the eight possible result patterns
have probabilities summing to one on a known history, then uses the same law
for scoring and for replicating screens from fitted histories.

## Try both small and large date shifts

A shift of a few hours can explore dates close to a screen. A shift of a
day or more can move an event between checks. Choose a width with fixed
probabilities and let the corresponding `ShiftEventTime` update finish.

```julia
struct TwoTimeScales
    local_shift::ShiftEventTime
    broad_shift::ShiftEventTime
end

function Pathogen.apply_move(rng, move::TwoTimeScales, problem, draw, workspace)
    shift = rand(rng) < 0.75 ? move.local_shift : move.broad_shift
    return apply_move(rng, shift, problem, draw, workspace)
end

schedule = Schedule(ResamplePath(), TwoTimeScales(ShiftEventTime(0.2), ShiftEventTime(1.25));
    path_attempts=4)
```

Each component applies its own Metropolis–Hastings correction using the
full fitted target and rejects proposals outside the allowed histories. A Metropolis–Hastings step
compares a proposed history with the current one, accounting for
the chance of proposing the move in each direction.
Both preserve the same fitted distribution, so selecting between them
with probabilities independent of the current draw also preserves that
distribution. The widths are in days and the script fixes them before
the run. When a date shift is unavailable the selected update can stay
at its starting state. `ResamplePath()` can add or remove infections,
so the schedule can also explore uncertainty about who acquired infection.

## Count overlap in each history

Infectious status changes only when an event occurs. Check the count on
day 2 after any events at that time, then at every event before day 4.
Use the resulting yes or no as the answer for that entire history.

```julia
function infectious_overlap(history, from, to)
    state_counts(history, from)[:I] >= 2 && return true
    return any(event -> from < event.time < to &&
        state_counts(history, event.time)[:I] >= 2, history)
end

question = CustomQuestion("At least two infectious residents between checks",
    draw -> infectious_overlap(draw.history, 2.0, 4.0); outcome=:binary, always_defined=true)
```

Pass the question and schedule to `recommend` with the generated records.
`posterior_estimates` averages the answers over retained draws. Here the
answer is defined for every draw, including histories with no overlap.

```@example cedar
include("docs/examples/extensions/extensions.jl")
result = ExtensionLesson.cedar_court()
result.estimate[:, [:question, :estimate, :draws]]
```

For each retained history, `observe(rng, fit, draw)` repeats the three
scheduled screens. Compare the number of positive pools in the original
records with the distribution of that count across replicates.

```@example cedar
result.predictive
```

The short run checks that the extensions work together. Use longer
independent chains and [check precision](questions.md) before reporting the
overlap probability.
