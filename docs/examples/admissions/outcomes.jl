module WardOutcomes

using Pathogen, CSV, StableRNGs, Statistics

admissions() = CSV.read(joinpath(@__DIR__, "admissions.csv"), DataFrame)

function recorded_outcomes()
  rows = dropmissing(admissions(), [:days, :outcome])
  @assert nrow(rows) == 251 && minimum(rows.days) == 0
  return rows
end

# Admission is time zero for each record. The endpoint day d tells us
# the exit was in (d, d+1]. Each admission has just one possible exit.
function build(; seed=31, chains=4)
  data = recorded_outcomes()
  n = nrow(data)
  g = DiseaseGraph([:admitted, :discharged, :died], [
    Transition(:discharge, :admitted, :discharged),
    Transition(:death, :admitted, :died)
  ])
  m = EpidemicModel(ILM, g, Population(data), fill(:admitted, n),
                    (0, maximum(data.days)+1),
                    (discharge=RateFormula(:a), death=RateFormula(:b)))
  constraints = [EventWindow(i, Symbol(r.outcome), r.days, r.days+1)
                 for (i,r) in enumerate(eachrow(data))]
  fit = MCMC(m; parameters=(a=0.1, b=0.1),
             priors=(a=Gamma(1, 0.1), b=Gamma(1, 0.1)), constraints)
  rng = StableRNG(seed)
  for c in 1:chains
    events = [Event(w.individual, w.individual, w.transition, w.lower + rand(rng))
              for w in constraints]
    initial = History(g, m.initial, m.window, events)
    start!(rng, fit; history=initial, parameters=(a=0.02+0.2rand(rng), b=0.02+0.2rand(rng)))
  end
  return fit
end

# This extension is local to the model built above. No exits affect
# anyone else's rates. Given the two rates and the recorded outcome
# days, the exact times have independent truncated exponential laws.
struct WithinDay end
function Pathogen.apply_move(rng, ::WithinDay, problem, draw, work)
  m, p = problem.model, draw.parameters
  rate = p.a + p.b
  offset() = -log1p(rand(rng) * expm1(-rate)) / rate
  events = [Event(w.individual, w.individual, w.transition, w.lower + offset())
            for w in problem.constraints]
  h = History(m.graph, m.initial, m.window, events)
  score = replay(m, h, p; priors=problem.priors, incremental=true)
  return HistoryDraw(h, p, nothing, score)
end

moves() = (WithinDay(), RateGibbs(:a, :b))

function sample(; warmup=100, draws=500, kwargs...)
  fit = build(; kwargs...)
  schedule = moves()
  iterate!(fit, warmup; moves=schedule, save_every=0)
  iterate!(fit, draws; moves=schedule)
  rates = history_draws(fit, 1)
  rates.total = rates.a + rates.b
  rates.share = rates.b ./ rates.total
  return rates
end

# Check the posterior by integrating each interval instead of sampling it.
function exact_means()
  data = recorded_outcomes()
  n = nrow(data)
  deaths = count(==("death"), data.outcome)
  u = inv.(sum(data.days) + 10 .+ (0:n))
  return (total=sum(u) + sum(abs2, u) / sum(u), share=(deaths+1)/(n+2))
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  using Statistics
  println(WardOutcomes.exact_means())
  draws = WardOutcomes.sample()
  println((total=mean(draws.total), share=mean(draws.share)))
end
