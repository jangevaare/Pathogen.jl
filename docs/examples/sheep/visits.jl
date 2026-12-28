module SheepVisits

using Pathogen, CSV, StableRNGs, Statistics
using DataFrames
import Pathogen: DiseaseGraph, Transition

intervals() = CSV.read(joinpath(@__DIR__, "intervals.csv"), DataFrame)

# These states describe a detectable marker. There is no pair transmission term.
const marker = DiseaseGraph([:negative, :positive], [
  Transition(:appear, :negative, :positive; acquisition=true),
  Transition(:clear, :positive, :negative)
])

function follow(initial, years, rates; negatives=Float64[])
  m = EpidemicModel(ILM, marker, Population(DataFrame(id=[1])),
                    [initial], (0, years), rates)
  tests = VisitSchedule([(1, t) for t in negatives]; positive_states=[:positive])
  fit = MCMC(m, tests, falses(length(negatives)))
  # A single supported starting record supplies the fixed rates. The filter
  # integrates over the animal's entire path, including its number of episodes.
  start!(StableRNG(8), fit; history=History(marker, m.initial, m.window))
  return conditional_status(fit, 1; burnin=0)
end

function log_likelihood(data, rates)
  # Given the initial result, the likelihood is a product of transition
  # probabilities. Use the elapsed days as keys to avoid repeated calculations.
  probabilities = Dict{Tuple{Symbol,Int},Dict{Symbol,Float64}}()
  total = 0.0
  for r in eachrow(data)
    days = r.end_day - r.start_day
    initial = r.start_positive == 1 ? :positive : :negative
    final = r.end_positive == 1 ? :positive : :negative
    weights = get!(probabilities, (initial, days)) do
      follow(initial, days / 365.25, rates).states
    end
    total += log(weights[final])
  end
  return total
end

function hidden_periods(data, rates)
  gaps = filter(r -> r.start_positive == r.end_positive == 0, data)
  between = map(eachrow(gaps)) do r
    gap = (r.end_day - r.start_day) / 365.25
    follow(:negative, gap, rates; negatives=[gap]).ever
  end

  # An animal with several visits contributes once to the second average.
  animals = Float64[]
  for animal in groupby(data, :animal)
    first(animal.start_positive) == 0 && all(iszero, animal.end_positive) || continue
    visits = sort(animal.end_day) ./ 365.25
    push!(animals, follow(:negative, last(visits), rates; negatives=visits).ever)
  end
  return (gaps=length(between), probability_per_gap=mean(between),
          animals=length(animals), probability_per_animal=mean(animals))
end

function compare()
  data = intervals()
  fixed = (appear=0.5, clear=1.0)
  # Fitted by msm in compare.R, in rates per year.
  fitted = (appear=0.417623466, clear=1.195666437)
  before = log_likelihood(data, fixed)
  after = log_likelihood(data, fitted)
  @assert isapprox(before, -240.369130268506; atol=1e-8)
  @assert isapprox(after, -237.515647074291; atol=1e-8)
  result = hidden_periods(data, fitted)
  @assert (result.gaps, result.animals) == (328, 57)
  @assert isapprox(result.probability_per_gap, 0.1082; atol=0.00005)
  @assert isapprox(result.probability_per_animal, 0.3564; atol=0.00005)
  return (; before, after, result...)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  println(SheepVisits.compare())
end
