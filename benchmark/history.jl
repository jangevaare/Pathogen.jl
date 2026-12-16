# OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=. benchmark/history.jl 100 200 400
module HistoryBenchmark

using Pathogen, Printf, Random

const forms = (:full_lazy, :sparse_lazy, :dense_rates, :dense_distances, :factorized, :total_only)
const seed = 147229
const followup = (0.0, 1.0)
const spark = 0.125
const recovery = 0.5

function fixture(n, episodes, source_count)
  graph = DiseaseGraph([:susceptible, :infectious],
                       [Transition(:acquire, :susceptible, :infectious; acquisition=true),
                        Transition(:recover, :infectious, :susceptible)]; infectious=[:infectious])
  initial = [:infectious; fill(:susceptible, n - 1)]
  # The potential sources share a location. The other individuals can acquire
  # infection and recover, but have exactly zero shedding in this fixture.
  sources = collect(1:source_count)
  positions = [i in sources ? 0.0 : 1.0 + i / n for i in 1:n]
  shedding = [i in sources ? (8 + mod(i, 4)) / 128 : 0.0 for i in 1:n]
  susceptibility = [(8 + mod(i, 5)) / 8 for i in 1:n]
  risks = DataFrame(position=positions, shedding=shedding, susceptibility=susceptibility)
  occurrences = Occurrence[]
  for k in 1:episodes
    offset = k / (4 * (episodes + 1))
    push!(occurrences, Occurrence(2k - 1, k + 1, :acquire, 0.125 + offset))
    push!(occurrences, Occurrence(2k, k + 1, :recover, 0.625 + offset))
  end
  history = History(graph, initial, followup, occurrences)
  return (history=history, risks=risks, sources=sources)
end

function build_model(form, fixture)
  history, risks, sources = fixture.history, fixture.risks, fixture.sources
  n = length(history.initial)
  positions = risks.position::Vector{Float64}
  shedding = risks.shedding::Vector{Float64}
  susceptibility = risks.susceptibility::Vector{Float64}
  distance(i, j) = abs(positions[j] - positions[i])
  rate(i, j, d) = shedding[j] * susceptibility[i] / (1 + d)
  lazy_pair(p, pop, i, j, states, period) = rate(i, j, distance(i, j))
  stored_distance_pair(p, pop, i, j, states, period) = rate(i, j, pop.distances[j, i])
  population = if form === :dense_distances
    Population(risks, [distance(i, j) for j in 1:n, i in 1:n])
  else
    Population(risks)
  end
  acquire = if form === :full_lazy
    SourceRates(spark, lazy_pair)
  elseif form === :sparse_lazy
    candidates = [i in sources ? [j for j in sources if j != i] : sources for i in 1:n]
    SourceRates(spark, lazy_pair; candidates=candidates)
  elseif form === :dense_rates
    rates = [rate(i, j, distance(i, j)) for j in 1:n, i in 1:n]
    SourceRates(spark, rates)
  elseif form === :dense_distances
    SourceRates(spark, stored_distance_pair)
  else
    recipient = susceptibility ./ (1 .+ positions)
    if form === :factorized
      SourceRates(spark, FactorizedRates(recipient, shedding))
    elseif form === :total_only
      function total(p, pop, i, states, period)
        mass = 0.0
        for j in sources
          if states[j] === :infectious
            mass += shedding[j]
          end
        end
        return spark + recipient[i] * mass
      end
      total
    else
      throw(ArgumentError("Unknown rate representation $form"))
    end
  end
  return EpidemicModel(ContinuousTimeILM, history.graph, population, history.initial,
                       followup, (acquire=acquire, recover=recovery))
end

function measure(f, repetitions)
  result = f()
  seconds = Inf
  bytes = typemax(Int)
  for _ in 1:repetitions
    sample = @timed f()
    seconds = min(seconds, sample[2])
    bytes = min(bytes, sample[3])
  end
  return (result=result, seconds=seconds, bytes=bytes)
end

function run_fit(model, history, sweeps)
  rng = MersenneTwister(seed)
  fit = MCMC(model; hidden=[2])
  start!(rng, fit; history=history)
  iterate!(rng, fit, sweeps)
  return fit
end

function run_fixture(n, episodes, source_count, sweeps, repetitions)
  data = fixture(n, episodes, source_count)
  reference_model = build_model(:full_lazy, data)
  expected = sum(replay(reference_model, data.history))
  @assert isfinite(expected)
  for form in forms
    setup = measure(() -> build_model(form, data), repetitions)
    model = setup.result
    workspace_setup = measure(() -> HistoryWorkspace(model), repetitions)
    workspace = workspace_setup.result
    score = measure(() -> sum(replay(model, data.history; workspace=workspace)), repetitions)
    @assert isapprox(score.result, expected; atol=1e-10, rtol=1e-11)
    fit = measure(() -> run_fit(model, data.history, sweeps), repetitions)
    draws = first(fit.result.markov_chains).draws
    @assert length(draws) > 1
    draw = last(draws)
    @assert draw.sources === nothing
    @assert isapprox(sum(draw.score), sum(replay(reference_model, draw.history)); atol=1e-10, rtol=1e-11)

    retained_per_draw = (Base.summarysize(draws) - Base.summarysize(draws[1:1])) / (length(draws) - 1)
    distance_bytes = model.population.distances === nothing ? 0 : Base.summarysize(model.population.distances)
    @printf("%d\t%d\t%d\t%s\t%.3f\t%d\t%d\t%d\t%.3f\t%d\t%.3f\t%d\t%.3f\t%d\t%.0f\t%.12f\n",
            n, length(data.history.events), source_count, string(form), 1000 * setup.seconds, setup.bytes,
            Base.summarysize(model), distance_bytes, 1000 * workspace_setup.seconds, Base.summarysize(workspace),
            1000 * score.seconds, score.bytes, 1000 * fit.seconds, fit.bytes, retained_per_draw, score.result)
  end
end

function main(args)
  sizes = isempty(args) ? [100, 200, 400] : parse.(Int, args)
  sweeps = parse(Int, get(ENV, "PATHOGEN_HISTORY_SWEEPS", "8"))
  repetitions = parse(Int, get(ENV, "PATHOGEN_HISTORY_REPETITIONS", "3"))
  source_limit = get(ENV, "PATHOGEN_HISTORY_SOURCES", "8")
  max_sources = source_limit == "all" ? maximum(sizes) : parse(Int, source_limit)
  all(n -> n >= 3, sizes) || throw(ArgumentError("Population sizes must be at least three"))
  sweeps > 0 && repetitions > 0 && max_sources > 0 ||
    throw(ArgumentError("Sweeps, repetitions and source limit must be positive"))
  println("# Julia $(VERSION), seed $seed, $sweeps fit sweeps, best of $repetitions after warmup")
  println("n\tevents\tpotential_sources\tform\tsetup_ms\tsetup_alloc_B\tmodel_B\tdistance_B\tworkspace_ms\tworkspace_B\treplay_ms\treplay_alloc_B\tfit_ms\tfit_alloc_B\tretained_B_per_draw\tlog_score")
  for n in sizes
    for episodes in unique([min(8, n - 1), n ÷ 2])
      run_fixture(n, episodes, min(n, max_sources), sweeps, repetitions)
    end
  end
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  HistoryBenchmark.main(ARGS)
end
