module DatesAndParents

if !isdefined(@__MODULE__, :StudyTools)
    include("../study_tools.jl")
end

using Pathogen, CSV, StableRNGs, Statistics
using DataFrames, Distributions, PhyloModels

# All columns in the simulated alignment use the same substitution law.
# Their order has no effect on the likelihood. Repeated columns retain
# their counts, including sites that are identical in all 30 samples.
function observed()
  dates = CSV.read(joinpath(@__DIR__, "sample.csv"), DataFrame)
  sites = CSV.read(joinpath(@__DIR__, "patterns.csv"), DataFrame; stringtype=String)
  @assert dates.id == 1:30 && nrow(sites) == 55 && sum(sites.n) == 10_000
  @assert all(s -> occursin(r"^[ACGT]{30}$",s), sites.pattern)
  function sequence(i)
    return DNASeq(join(repeat(string(r.pattern[i]), r.n) for r in eachrow(sites)))
  end
  return [SequenceSample(i, i, d, sequence(i)) for (i,d) in enumerate(dates.sample)]
end

clock(p) = JC69(p.clock)

function build(; seed=484, chains=4, root=-14.0, outside=0.01, clock_mean=1e-4,
               sequenced=nothing)
  rng = StableRNG(seed)
  samples = observed()
  n = length(samples)
  pop = Population(DataFrame(id=1:n))
  # Only the sequence evidence changes. Collection dates still constrain
  # all 30 infections, including people who may link two sequenced cases.
  retained = samples
  if sequenced !== nothing
    ids = collect(sequenced)
    !isempty(ids) && allunique(ids) &&
      all(i -> i isa Integer && !(i isa Bool) && 1 <= i <= n, ids) ||
      throw(ArgumentError("Choose one or more distinct case numbers from 1 to $n"))
    retained = [s for s in samples if s.individual in ids]
  end
  # A common ancestor before follow-up allows related introductions.
  data = GeneticData(clock, retained; root)
  pressure = SourceRates(outside, fill(1/(n-1), n, n))
  m = PhyloILM(pop, SI(pressure); initial=fill(:S, n), window=(-1, 14), genetics=data)
  # Each integer delay of 1, 2 or 3 days represents a one-day interval.
  bounds = [EventWindow(s.individual, :S => :I, s.time-3.5, s.time-0.5)
            for s in samples]
  prior = Gamma(2, clock_mean/2)
  fit = MCMC(m; constraints=bounds, parameters=(clock=clock_mean,),
             priors=(clock=prior,), substitution_parameters=(:clock,))
  # Initialization uses only the three-day windows and prior.
  for chain in 1:chains
    events = [Event(w.individual, w.individual, :S => :I,
                    w.lower + rand(rng)*(w.upper-w.lower)) for w in bounds]
    start!(rng, fit; history=History(m, events),
           parameters=(clock=rand(rng,prior),))
  end
  return fit
end

function moves()
  # One infection per case is fixed by the records and the SI graph.
  return (ShiftEventTime(0.7), ShiftEventTime(0.7), ResampleSources(),
          PairTimeMove(:gap; linked=true), ReverseTransmission(),
          SubtreeMove(), SubtreeMove(; width=0.4),
          UpdateParameters(; block=:clock, covariance=fill(1e-9, 1, 1)))
end

function run_fit(; warmup=500, sweeps=2500, every=5, kwargs...)
  0 < every <= sweeps || throw(ArgumentError("Choose a recording interval within the production run"))
  starts = build(; kwargs...)
  fit = StudyTools.analyse(starts, (ClockRate(), InfectionDate(1), InfectedBy(1, 0));
      planning=StableRNG(485), production=StableRNG(486), chains=length(starts.markov_chains),
      warmup, sweeps, save_every=every)
  return fit
end

# This exercise has one acquisition per person and every sampled person
# belongs to the roster. Zero means introduction from outside that roster.
function records(fit)
  rows = DataFrame(chain=Int[], sweep=Int[], id=Int[], day=Float64[], parent=Int[],
                   clock=Float64[], genetic=Float64[])
  for (c,mc) in enumerate(fit.markov_chains), k in 2:length(mc.draws)
    d = mc.draws[k]
    for edge in d.sources
      i = edge.child.individual
      event = only(acquisitions(d.history, i))
      parent = edge.source === nothing ? 0 : edge.source.individual
      push!(rows, (c, mc.saved_sweeps[k], i, event.time, parent,
                   d.parameters.clock, d.components.genetic))
    end
  end
  return rows
end

# Both scripts return one row per person per saved sweep. Put R and
# Julia dates on the same calendar only when summarizing the results.
function case_summary(draws, i)
  sub = draws[draws.id .== i, :]
  sample = CSV.read(joinpath(@__DIR__, "sample.csv"), DataFrame).sample[i]
  days = floor.(Int, sub.day .+ 0.5)
  delay = sample .- days
  @assert all(in(1:3), delay)
  @assert all(p -> 0 <= p <= 30 && p != i, sub.parent)
  origins = DataFrame(parent=0:30, probability=[mean(sub.parent .== p) for p in 0:30])
  @assert sum(origins.probability) ≈ 1
  return (sample=sample, median_day=median(sub.day),
          interval=quantile(sub.day,[0.025,0.975]),
          delay=[mean(delay .== d) for d in 1:3],
          origins=sort(origins, :probability; rev=true))
end

# The validation file is opened only after the chains have run.
function check_reconstruction(draws)
  truth = CSV.read(joinpath(@__DIR__, "validation.csv"), DataFrame; missingstring="NA")
  rows = DataFrame(id=Int[], introduction=Bool[], support=Float64[],
                   day_support=Float64[], error_days=Float64[])
  for r in eachrow(truth)
    subset = draws[draws.id .== r.id, :]
    @assert !isempty(subset) && all(isfinite, subset.day)
    support = mean(subset.parent .== coalesce(r.parent, 0))
    matched = mean(floor.(Int, subset.day .+ 0.5) .== r.first_day)
    error = abs(mean(subset.day) - r.first_day)
    push!(rows, (r.id, ismissing(r.parent), support, matched, error))
  end
  return rows
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  using Statistics, Pathogen
  fit = DatesAndParents.run_fit()
  display(move_diagnostics(fit))
  check = DatesAndParents.check_reconstruction(DatesAndParents.records(fit))
  display(combine(groupby(check, :introduction), nrow, :support => mean,
                  :day_support => mean, :error_days => mean))
end
