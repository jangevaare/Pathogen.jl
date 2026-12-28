module Illustrations

using Pathogen, StableRNGs, JSON
using DataFrames, PhyloModels
import Pathogen: DiseaseGraph, LikelihoodWorkspace

include("examples/reproduction/change.jl")
include("examples/notifications/counts.jl")
include("examples/plans/questions.jl")
include("examples/cokids/households.jl")
include("examples/contacts/weights.jl")
include("examples/admissions/outcomes.jl")
include("examples/voyages/voyages.jl")
# Reuse just the independent matrix calculation for the sensitivity slider.
module ContactSequences
using LinearAlgebra
import ...NotebookPages
NotebookPages.run!(@__MODULE__, "phylo", cell -> "reference" in get(cell["metadata"], "tags", []))
end
include("examples/dates-and-parents/competing_sources.jl")

function growth()
  sim, entry = ChangingContacts.outbreak()
  daily = episode_incidence(sim, 0:45)
  cohorts = Dict{String,Any}()
  for cutoff in (20, 30, 45)
    table = cohort_reproduction(sim, 0:5:cutoff; cutoff)
    cohorts[string(cutoff)] = [
      (left=r.left, right=r.right, r=r.realized_R, cases=r.episodes,
       children=r.offspring, active=r.active_at_cutoff) for r in eachrow(table)
    ]
  end
  windows = Dict{String,Any}()
  for days in (3, 7, 14), mean in (3.0, 5.0, 7.0)
    rt = ChangingContacts.instantaneous(sim, entry; days, generation_mean=mean)
    @assert all(==(:ok), rt.status)
    windows["$days-$(Int(mean))"] = [
      (endday=r.right, rt=r.Rt, lower=r.lower, upper=r.upper) for r in eachrow(rt)
    ]
  end
  reference = ChangingContacts.conditions(sim)
  @assert reference.potential[1] ≈ 5 * 0.42 * 472/479
  @assert reference.susceptible[end] + sum(daily.local_cases) + sum(daily.imported) == 472
  return (cases=daily.local_cases, imports=daily.imported, windows=windows,
          potential=reference.potential, susceptible=reference.susceptible,
          cohorts=cohorts)
end

# Four fictional people. A returns to susceptibility, then acquires
# a second episode from B. D has two negative tests.
const tests = [(1,5.5), (4,2.0), (4,11.0)]
const sample_dates = [(1,1.75), (2,5.0), (3,7.0), (1,8.0)]

function example(family)
  pop = Population(DataFrame(id=1:4))
  g = DiseaseGraph(:SIS)
  genetics = if family === PhyloILM
    seq = ["AACC","ATCC","ATGC","ATCG"]
    samples = [SequenceSample(i,host,t,DNASeq(seq[i]))
               for (i,(host,t)) in enumerate(sample_dates)]
    GeneticData(JC69(0.08), samples; root=0.0)
  end
  m = EpidemicModel(family, g, pop, fill(:S,4), (0,12),
                    (acquire=SourceRates(0.06,fill(0.12,4,4)), recover=0.24); genetics)
  h = History(g, m.initial, m.window, [
    Event(1,1,:acquire,1),    Event(2,2,:acquire,2),
    Event(3,3,:acquire,3.25), Event(4,1,:recover,4),
    Event(5,1,:acquire,6.25), Event(6,3,:recover,8.5),
    Event(7,2,:recover,10.25)
  ])
  a, b, c, again = EpisodeID(1,1), EpisodeID(2,2), EpisodeID(3,3), EpisodeID(1,5)
  parents = [Transmission(a,nothing), Transmission(b,a),
             Transmission(c,b), Transmission(again,b)]
  law = VisitSchedule(tests; sensitivity=0.90, specificity=0.95)
  fit = MCMC(m, law, fill(false,3))
  start!(StableRNG(27), fit; history=h, sources=family === ILM ? nothing : parents)
  return fit
end

function snapshot(state, score)
  h, links = state.history, state.transmissions
  episodes = NamedTuple[]
  for event in acquisitions(h)
    parent = if links !== nothing
      source = only(l.source for l in links if l.child.id == event.id)
      source === nothing ? 0 : source.id
    end
    endings = [e.time for e in events_for(h,event.individual)
               if e.time > event.time && e.transition === :recover]
    stop = isempty(endings) ? nothing : first(endings)
    push!(episodes, (id=event.id, person=event.individual, start=event.time, stop=stop, parent=parent))
  end
  return (episodes=episodes, score=(epidemic=score.epidemic, observation=score.observation,
                           source=isfinite(score.source) ? score.source : nothing,
                           genetic=score.genetic, prior=score.prior,
                           total=hasproperty(score, :failed_check) ? nothing : sum(score)))
end

# Pick an illustrative outcome of each move, always from the same starting
# history. This selection is for teaching and cannot estimate acceptance.
function illustration(keep, fit, family, move, seed)
  rng = StableRNG(seed)
  current = only(fit.markov_chains).current
  before = snapshot(current.state, current.score)
  work = LikelihoodWorkspace(fit.problem.model)
  for attempt in 1:1200
    updated = apply_move(rng, move, fit.problem, current, work)
    updated === current && continue
    after = snapshot(updated.state, updated.score)
    keep(after.episodes) || continue
    score = logtarget(fit, updated.state; components=true).components
    @assert score ≈ updated.score
    @assert current.score ≈ logtarget(fit, current.state; components=true).components
    @assert logtarget(fit, updated.state) ≈ sum(score)
    return (; before, after, family=string(family === ILM ? :ILM : family === TNILM ? :TNILM : :PhyloILM), attempt)
  end
  error("No illustrative draw for $move")
end

episode(rows, id) = only(e for e in rows if e.id == id)
begins(rows, id) = episode(rows, id).start
parent(rows, id) = episode(rows, id).parent

function examples()
  ilm = example(ILM)
  tn = example(TNILM)
  phylo = example(PhyloILM)
  moves = Dict{String,Any}()
  for (label,op,seed) in [("shift",ShiftEventTime(1.2),230), ("time",EventTimeGibbs(),529)]
    moves[label] = illustration(tn, TNILM, op, seed) do rows
      abs(begins(rows,3) - 3.25) > 0.55
    end
  end
  for (label,op,seed) in [("forward",ResamplePath(),231), ("conditional",ConditionalPath(4),260)]
    moves[label] = illustration(ilm, ILM, op, seed) do rows
      length(rows) == 5 && any(e -> e.person == 4 && e.start > 2 &&
        e.stop !== nothing && e.stop < 11 && e.stop-e.start > 1, rows)
    end
  end
  moves["swap"] = illustration(ilm, ILM, SwapPaths(), 12) do rows
    any(e -> e.person == 3 && e.start == 2, rows) &&
    any(e -> e.person == 2 && e.start == 3.25, rows)
  end
  moves["parent"] = illustration(tn, TNILM, ResampleSources(), 35) do rows
    parent(rows,3) == 1 && parent(rows,5) == 2 && parent(rows,2) == 1
  end
  moves["linked"] = illustration(tn, TNILM, LinkedShift(1.75), 93) do rows
    abs(begins(rows,2) - 2) > 0.65 && begins(rows,3) != 3.25
  end
  for (mode,label) in [(:translate,"translate"), (:gap,"gap")]
    op = PairTimeMove(mode; linked=true, pair=(2,3), width=2.0)
    moves[label] = illustration(tn, TNILM, op, 94) do rows
      mode === :gap ? begins(rows,2) - begins(rows,3) > 0.65 : begins(rows,2) > 2.7
    end
  end
  switch = ReverseTransmission(; pair=(2,3))
  moves["reverse"] = illustration(x -> parent(x,2) == 3, tn, TNILM, switch, 130)
  moves["temporary"] = illustration(ilm, ILM, WithSources(switch), 111) do rows
    begins(rows,2) > begins(rows,3)
  end
  moves["subtree"] = illustration(tn,TNILM,SubtreeMove(),239) do rows
    parent(rows,2) == 0
  end
  moves["genetic"] = illustration(phylo,PhyloILM,SubtreeMove(; width=1.2),173) do rows
    parent(rows,2) == 0 && abs(begins(rows,2)-2) > 0.4
  end

  # Force a specific counterexample. Keep the parents while moving
  # A's recovery before B's acquisition. Full replay must reject it.
  d = only(tn.markov_chains).current
  earlier = retime(d.state.history, 4, 1.5)
  proposed = EpidemicState(earlier, d.state.transmissions, d.state.parameters)
  score = logtarget(tn, proposed; components=true).components
  @assert isfinite(score.epidemic) && score.source == -Inf
  moves["invalid"] = (before=moves["linked"].before,
                      after=snapshot(proposed,score),
                      family="TNILM", attempt=0)
  return (; moves, tests, samples=sample_dates)
end

function household_sizes()
  return Dict(group => (
        counts=CoKids.observed(group),
        intervals=CoKids.interval.(CoKids.observed(group),sum(CoKids.observed(group))),
        frequencies=[CoKids.expected(group; stages=k) for k in 1:50],
    ) for group in ("child","adult"))
end

function notifications()
  counts = Notifications.read_counts()
  results = Notifications.scenarios()
  curves = Dict(key => [(date=r.date, rt=r.Rt, lower=r.lower, upper=r.upper,
                         pressure=r.pressure, cases=Int(r.local_cases))
                        for r in eachrow(df)] for (key,df) in pairs(results))
  return (dates=counts.date, cases=counts.local_cases,
          imports=counts.overseas .+ counts.interstate, curves=curves)
end

function contact_pairs()
  c,d = ContactMeasures.weights()
  names = collect('A':'F')
  data = ContactMeasures.observed()
  rows = map(eachrow(data)) do r
    i,j = r.first_id, r.second_id
    (pair=string(names[i],names[j]), count=r.encounters, seconds=r.seconds,
     c=c[i,j], d=d[i,j])
  end
  @assert length(rows)==15
  reference = ContactMeasures.compare()
  @assert reference.from_E ≈ [4840/11600, 0.4799930472291789, 152/284]
  return rows
end

function ward_checks()
  checks(start) = [merge((;stop), WardOutcomes.timing_check(stop;start))
                   for stop in (start+1):14]
  all, later = checks(0), checks(2)
  @assert all[2].exits == 99 && all[2].observed == 91
  @assert later[3].exits == 75 && later[3].observed == 48
  return (; all, later)
end

function passenger_counts()
  r = VoyageReports.voyages()[10,:]
  before = [VoyageReports.allocations(r; odds_ratio=q).before for q in (0.5,1,1.5,2,3)]
  @assert first(VoyageReports.compare(r)) ≈ 0.4629274721042886
  @assert VoyageReports.compare(r).after ≈ 0.004993782818634012
  return (; passengers=r.passengers, crew=r.crew, observed=r.passenger_reports,
          total=r.passenger_reports+r.crew_reports, before)
end

# Evaluate the same continuous-time calculation as the Julia example.
# Only the sensitivity control has discrete percentage points.
function intermediary()
  rows(key) = [ContactSequences.exact(key; sensitivity=i/100) for i in 40:100]
  return (one=rows(:one), match=rows(:match), different=rows(:different))
end

function write_data(file)
  data = (growth=growth(), paths=examples(), plans=Plans.choices(),
          households=household_sizes(), notifications=notifications(), contacts=contact_pairs(),
          wards=ward_checks(), voyages=passenger_counts(), intermediary=intermediary(),
          shared_source=CompetingSources.contact_exact())
  open(file, "w") do io
    print(io, "window.PathogenFigures = ", JSON.json(data), ";\n")
  end
end

end
