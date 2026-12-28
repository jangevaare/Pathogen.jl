module WardOutcomes

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, CSV, StableRNGs, Statistics
using DataFrames, Distributions

admissions() = CSV.read(joinpath(@__DIR__, "admissions.csv"), DataFrame)

function recorded_outcomes()
  rows = dropmissing(admissions(), [:days, :outcome])
  @assert nrow(rows) == 251 && minimum(rows.days) == 0
  return rows
end

# Under constant rates the exit day and the cause are independent.
# Given the number of deaths, any set of that size is equally likely.
function timing_check(stop; start=0)
  rows = recorded_outcomes()
  rows = rows[rows.days .>= start, :]
  deaths = rows.outcome .== "death"
  early = rows.days .< stop
  n, d, k = nrow(rows), sum(deaths), sum(early)
  0 < k < n || throw(ArgumentError("Choose a day with exits on both sides"))
  law = Hypergeometric(d,n-d,k)
  return (n=n, deaths=d, exits=k, observed=sum(early .& deaths),
          expected=mean(law), lower=quantile(law,0.025), upper=quantile(law,0.975))
end

# Admission is time zero for each record. The endpoint day d tells us
# the exit was in (d, d+1]. Each admission has just one possible exit.
function build(; change=nothing, seed=31, chains=4)
  data = recorded_outcomes()
  n = nrow(data)
  days = maximum(data.days)+1
  rates = (discharge=RateFormula(:a), death=RateFormula(:b))
  changes = Int[]
  parameters = (a=0.1, b=0.1)
  if change !== nothing
    change isa Integer && 0 < change < days ||
      throw(ArgumentError("Specify a whole day inside follow-up"))
    push!(changes,change)
    # An exit day falls wholly within one of the two periods.
    early = LocalRate((p,pop,i,s,k) -> k == 1; parameters=(), states=false, period=true)
    late = LocalRate((p,pop,i,s,k) -> k == 2; parameters=(), states=false, period=true)
    rates = (discharge=RateFormula(:a)*early + RateFormula(:later_a)*late,
             death=RateFormula(:b)*early + RateFormula(:later_b)*late)
    parameters = (a=0.1, b=0.1, later_a=0.1, later_b=0.1)
  end
  course = DiseaseProcess(:admitted, :discharged, :died)
  course[:admitted, :discharged] = rates.discharge
  course[:admitted, :died] = rates.death
  m = ILM(Population(data), course; initial=fill(:admitted, n), window=(0, days), changes)
  destination = Dict("discharge" => :discharged, "death" => :died)
  constraints = [EventWindow(i, :admitted => destination[r.outcome], r.days, r.days+1)
                 for (i,r) in enumerate(eachrow(data))]
  priors = map(_ -> Gamma(1,0.1), parameters)
  fit = MCMC(m; parameters, priors, constraints)
  rng = StableRNG(seed)
  for c in 1:chains
    events = [Event(w.individual, w.individual, w.transition, w.lower + rand(rng))
              for w in constraints]
    initial = History(m, events)
    start!(rng, fit; history=initial, parameters=map(_ -> 0.02+0.2rand(rng), parameters))
  end
  return fit
end

# This extension is local to the model built above. No exits affect
# anyone else's rates. Given the two rates and the recorded outcome
# days, the exact times have independent truncated exponential laws.
struct WithinDay end
function Pathogen.apply_move(rng, ::WithinDay, problem, draw, work)
  m, p = problem.model, draw.parameters
  function exit_event(w)
    later = !isempty(m.changes) && w.lower >= only(m.changes)
    rate = later ? p.later_a + p.later_b : p.a + p.b
    offset = -log1p(rand(rng) * expm1(-rate)) / rate
    Event(w.individual, w.individual, w.transition, w.lower + offset)
  end
  events = exit_event.(problem.constraints.windows)
  state = EpidemicState(History(m, events); parameters=p)
  score = logtarget(problem, state; components=true)
  return HistoryDraw(state, score.components)
end

function moves(change=nothing)
  first = (WithinDay(), RateGibbs(:a, :b))
  return change === nothing ? first : (first..., RateGibbs(:later_a, :later_b))
end

function sample(; warmup=100, draws=500, change=nothing, kwargs...)
  starts = build(; change, kwargs...)
  questions = map(ParameterValue, keys(starts.problem.priors))
  fit = StudyTools.analyse(starts, questions; planning=StableRNG(32), production=StableRNG(33),
                           chains=length(starts.markov_chains), warmup, sweeps=draws)
  rates = history_draws(fit, 1)
  rates.total = rates.a + rates.b
  rates.share = rates.b ./ rates.total
  if change !== nothing
    rates.later_total = rates.later_a + rates.later_b
    rates.later_share = rates.later_b ./ rates.later_total
  end
  return rates
end

# Check the posterior by integrating each interval instead of sampling it.
function exact_means(; change=nothing)
  data = recorded_outcomes()
  function period(start, stop)
    exits = (start .<= data.days) .& (data.days .< stop)
    deaths = count(==("death"), data.outcome[exits])
    # People still admitted at the boundary contribute full days at risk.
    exposure = sum(max(0,min(d,stop)-start) for d in data.days)
    n = sum(exits)
    u = inv.(exposure + 10 .+ (0:n))
    return (total=sum(u) + sum(abs2, u) / sum(u), share=(deaths+1)/(n+2))
  end
  days = maximum(data.days)+1
  change === nothing && return period(0,days)
  change isa Integer && 0 < change < days ||
    throw(ArgumentError("Specify a whole day inside follow-up"))
  early, late = period(0,change), period(change,days)
  return (; early..., later_total=late.total, later_share=late.share)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  using Statistics
  println(WardOutcomes.exact_means())
  draws = WardOutcomes.sample()
  println((total=mean(draws.total), share=mean(draws.share)))
  println(WardOutcomes.timing_check(2))
  println(WardOutcomes.exact_means(; change=2))
  println(WardOutcomes.timing_check(5; start=2))
end
