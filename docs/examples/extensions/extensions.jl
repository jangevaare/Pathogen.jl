module ExtensionLesson

using Pathogen, Random, StableRNGs
using DataFrames
import Pathogen: simulate!

function pooled_screen(days)
    # A false signal can occur with no infection. Each infectious resident
    # independently has a chance to contribute a detectable signal.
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

struct TwoTimeScales
    local_shift::ShiftEventTime
    broad_shift::ShiftEventTime
end

function Pathogen.apply_move(rng, move::TwoTimeScales, problem, draw, workspace)
    shift = rand(rng) < 0.75 ? move.local_shift : move.broad_shift
    return apply_move(rng, shift, problem, draw, workspace)
end

function infectious_overlap(history, from, to)
    state_counts(history, from)[:I] >= 2 && return true
    return any(event -> from < event.time < to &&
        state_counts(history, event.time)[:I] >= 2, history)
end

function cedar_court()
    days = (2.0, 4.0, 6.0)
    law = pooled_screen(days)
    residents = Population(DataFrame(id=1:4))
    disease = SIR(SourceRates(0.06, fill(0.24, 4, 4)), 0.35)
    model = ILM(residents, disease;
        initial=[:I, :S, :S, :S], window=(0.0, 6.0), observations=law)

    data_rng = StableRNG(416)
    simulation = simulate!(data_rng, Simulation(model))
    records = observe(data_rng, simulation)
    @assert isfinite(observation_loglikelihood(simulation.history, law, records.data))

    # Check the law on a history with one infectious resident throughout.
    empty = History(model)
    outcomes = Iterators.product(((false, true) for _ in days)...)
    @assert sum(data -> exp(observation_loglikelihood(empty, law, data)), outcomes) ≈ 1
    @assert observation_loglikelihood(empty, law, (false, false, false)) ≈ 3 * log(0.97 * 0.30)
    @assert observation_loglikelihood(empty, law, (false,)) == -Inf

    # The question includes day 2 and excludes day 4.
    for (day, expected) in ((2.0, true), (3.0, true), (4.0, false))
        one_acquisition = History(model,
            [Event(1, 2, :S => :I, day)])
        @assert infectious_overlap(one_acquisition, 2.0, 4.0) == expected
    end
    question = CustomQuestion("At least two infectious residents between checks",
        draw -> infectious_overlap(draw.history, 2.0, 4.0); outcome=:binary, always_defined=true)

    problem = InferenceProblem(records)
    plan = recommend(StableRNG(415), problem, question;
        chains=1, pilot=(refine=1, warmup=4, sweeps=8, batches=2))
    fit = infer(StableRNG(417), problem, plan; warmup=8, sweeps=48)

    # Advanced comparison on the same evidence. Check that a custom move runs
    # once in every sweep, including the eight discarded warmup sweeps.
    schedule = Schedule(ResamplePath(), TwoTimeScales(ShiftEventTime(0.2), ShiftEventTime(1.25));
        path_attempts=4)
    fit_rng = StableRNG(419)
    plan = recommend(fit_rng, fit.problem, question; schedule)
    comparison = infer(fit_rng, fit.problem, plan; history=empty, chains=1, warmup=8, sweeps=48)
    draws = only(fit.markov_chains).draws[2:end]

    @assert length(draws) == 48
    moves = move_diagnostics(comparison)
    @assert only(moves.attempts[moves.kind .== :callback]) == 56
    @assert all(draw -> sum(draw.components) ≈ logtarget(fit, draw.state), draws)

    estimate = posterior_estimates(fit)
    @assert only(estimate.occurrence) == 1.0
    overlaps = count(draw -> infectious_overlap(draw.history, 2.0, 4.0), draws)
    @assert only(estimate.estimate) ≈ overlaps / length(draws)

    predictive_rng = StableRNG(418)
    positive_counts = map(draw -> count(identity, observe(predictive_rng, fit, draw).data), draws)
    observed_count = count(identity, records.data)
    possible_counts = 0:length(days)
    predictive = DataFrame(
        positive_pools=possible_counts,
        observed=possible_counts .== observed_count,
        replicates=[count(==(k), positive_counts) for k in possible_counts],
    )
    @assert sum(predictive.replicates) == length(draws)
    return (; estimate, predictive)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    result = ExtensionLesson.cedar_court()
    display(result.estimate[:, [:question, :estimate, :draws]])
    display(result.predictive)
end
