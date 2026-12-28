# Run from the package directory with
# julia --project=. benchmark/likelihood.jl 40 80 160
#
# Both calculations condition on the same fixed follow-up and use the
# same recorded events. The full calculation is the independent check.
using Pathogen, DataFrames, Printf, Statistics

function likelihood_fixture(population_size)
  population_size >= 2 || throw(ArgumentError("Use at least two people"))
  people = Population(DataFrame(id=1:population_size))
  disease = SIR(SourceRates(0.01, fill(1/population_size,population_size,population_size)),0.5)
  cases = div(population_size,2)
  model = ILM(people, disease; initial=fill(:S,population_size), window=(0.,0.01 * cases+0.10))
  events = Event[]
  for person in 1:cases
    date = 0.01 * person
    push!(events,Event(person,:S => :I,date))
    # Separate removals from acquisitions so no event ordering is assumed.
    push!(events,Event(person,:I => :R,date + 0.055))
  end
  return model, EpidemicState(History(model,events))
end

function measure_likelihood(population_size)
  model, state = likelihood_fixture(population_size)
  problem = InferenceProblem(model)
  expected = loglikelihood(problem,state)
  @assert isfinite(expected)
  for incremental in (false,true), reuse in (false,true)
    workspace = reuse ? Pathogen.LikelihoodWorkspace(model) : nothing
    evaluate() = sum(Pathogen.replay(model,state; workspace,incremental))
    @assert evaluate() ≈ expected
    samples = [@timed evaluate() for _ in 1:5]
    @assert all(sample -> sample.value ≈ expected,samples)
    milliseconds = 1000 * median(sample.time for sample in samples)
    bytes = median(sample.bytes for sample in samples)
    @printf("| %d | %s | %s | %.4f | %.0f | %.9f |\n",population_size,
            incremental ? "incremental" : "full",reuse ? "reused" : "fresh",
            milliseconds,bytes,expected)
  end
end

println("| People | Hazard calculation | Workspace | Milliseconds | Allocated bytes | Log likelihood |")
println("|---:|---|---|---:|---:|---:|")
for population_size in (isempty(ARGS) ? [40,80,160] : parse.(Int,ARGS))
  measure_likelihood(population_size)
end
