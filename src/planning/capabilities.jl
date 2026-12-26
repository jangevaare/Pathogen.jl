# Planning reads declarations and recorded evidence before initialization.
# Evaluating callback rates requires an explicitly supplied pilot draw.
function _can_reach_acquisition(g, states, limit)
  frontier = unique(collect(states))
  seen = Set(frontier)
  for _ in 1:min(limit,length(g.states))
    next = Symbol[]
    for state in frontier, k in g.outgoing[state]
      edge = g.transitions[k]
      edge.acquisition && return true
      edge.to in seen && continue
      push!(seen,edge.to)
      push!(next,edge.to)
    end
    isempty(next) && return false
    frontier = next
  end
  return false
end

_rate_declarations(x) = (:callback,)
_rate_declarations(x::Real) = (:constant,)
_rate_declarations(x::AbstractArray) = (:array,)
_rate_declarations(x::SparseMatrixCSC) = (:sparse,)
_rate_declarations(x::LocalRate) = (:declared_local,)
_rate_declarations(x::RateFormula) =
  (:formula, (kind for t in x.terms for kind in _rate_declarations(t.coefficient))...)
_rate_declarations(x::FactorizedRates) =
  (:factorized, _rate_declarations(x.recipient)..., _rate_declarations(x.source)...)
_rate_declarations(x::SourceRates) =
  (_rate_declarations(x.external)..., _rate_declarations(x.pair)...)

function _planning_conditional_status(problem)
  bounded = Set(w.individual for w in problem.constraints)
  eligible = filter(i -> !(i in bounded),problem.hidden)
  isempty(eligible) && return 0
  return _conditional_status_issue(problem,first(eligible)) === nothing ? length(eligible) : 0
end

"""
    model_capabilities(fit; max_grid=100000)

Inspect which sampler operations can use the model's structure. Recurrence is
a property of the declared graph, and a potentially variable episode count
can still be fixed by evidence or zero hazards. Source integration conditions
on dates and risks. A PhyloILM can redraw one parent conditional on all other
links, with sequence scores included. Automatic rate Gibbs
eligibility includes the prior and numerical scale screens. Grid eligibility
accounts for fixed boundaries. Actual path events and auxiliary points take
additional space.
"""
function model_capabilities(fit::MCMC{DiseaseGraph,M};max_grid::Integer=100000) where M
  max_grid > 0 || throw(ArgumentError("Use a positive max_grid"))
  p, m = fit.problem, fit.problem.model
  g = m.graph
  has_paths = !isempty(p.hidden)
  fixed = m.conditioning === :fixed
  acquires = [e for e in g.transitions if e.acquisition]
  decomposed = !isempty(acquires) && _decomposed(m)
  recurrent = _can_reach_acquisition(g,(e.to for e in acquires),length(g.states))
  variable = fixed && _can_reach_acquisition(g,view(m.initial,p.hidden),p.nmax)
  movable = p.nmax > 0 && any(i -> !isempty(g.outgoing[m.initial[i]]),p.hidden)
  full_grid = fixed && has_paths && _fixed_grid_exceeds(p,max_grid)
  rate_notes = String[]
  blocks = _direct_blocks(p,rate_notes)
  hazard_structure = unique([kind for r in values(m.rates) for kind in _rate_declarations(r)])
  return (conditioning=m.conditioning, disease_states=length(g.states),
          transitions=length(g.transitions), branching_states=count(ks -> length(ks) > 1,values(g.outgoing)),
          recurrence=recurrent, hidden_people=length(p.hidden),
          episode_counts=variable ? :potentially_variable : :fixed,
          potentially_movable_dates=movable,
          decomposed_sources=decomposed, retained_sources=M !== ILM,
          network_prior=m.tnprior !== nothing, sequences=M === PhyloILM,
          source_integration=!decomposed ? :unavailable :
                             M === PhyloILM ? :conditional_on_other_links : :independent,
          linked_moves=decomposed && length(p.hidden) >= 2 && _linked_possible(m),
          hazard_structure=hazard_structure,
          fixed_observation_law=_fixed_evidence(p.law),
          exact_status_people=_planning_conditional_status(p),
          exact_rate_blocks=[move.block for move in blocks if move isa RateGibbs],
          rate_notes=rate_notes, exact_sir_dates=false,
          exact_sir_table_bytes=missing, conditional_grid_limit=max_grid,
          conditional_path=fixed && has_paths && !full_grid,
          fixed_boundaries_exceed_grid=full_grid, pinned_hidden_dates=_hidden_pins(p))
end

# Check the same date intervals used at initialization. An exposure
# before entry has no date to move, and the onset report can pin a
# removal even when the declared removal delay has positive width.
function _movable_course_date(dates,ext,initial,i)
  if isfinite(dates.infection[i])
    lower,upper = _onset_bounds(i,ext,dates)
    lower < upper && return true
    if initial[i] === State_S && ext.exposure !== nothing
      a,b = _exposure_bounds(lower,ext)
      a < b && return true
    end
  end
  if dates.removal !== nothing && isfinite(dates.removal[i])
    lower,upper = _removal_report_bounds(i,ext,dates)
    lower < upper && return true
  end
  return false
end

function model_capabilities(fit::MCMC{S,M};max_grid::Integer=100000) where {S<:DiseaseStateSequence,M}
  max_grid > 0 || throw(ArgumentError("Use a positive max_grid"))
  ext = fit.event_extents
  bounds = (ext.infection,ext.exposure,ext.removal)
  dates = fit.event_observations
  movable = any(i -> _movable_course_date(dates,ext,fit.starting_states,i),eachindex(dates.infection))
  n = length(fit.starting_states)
  exact_sir = S === SIR && M === TNILM && fit.transmission_network_prior === nothing &&
              all(b -> b === nothing || 0 <= b[1] <= b[2] < Inf,bounds)
  g = DiseaseGraph(S)
  return (conditioning=:legacy, disease_states=length(g.states),
          transitions=length(g.transitions), branching_states=0,
          recurrence=false, hidden_people=0, episode_counts=:fixed,
          potentially_movable_dates=movable, decomposed_sources=true,
          retained_sources=M !== ILM, network_prior=fit.transmission_network_prior !== nothing,
          sequences=M === PhyloILM,
          source_integration=M === PhyloILM ? :conditional_on_other_links : :independent,
          linked_moves=_course_pairs(_model_only(fit)), hazard_structure=[:one_pass_callbacks],
          fixed_observation_law=true, exact_status_people=0, exact_rate_blocks=Tuple[],
          rate_notes=String[], exact_sir_dates=exact_sir,
          exact_sir_table_bytes=exact_sir ? big(n)^2 * sizeof(Float64) : missing,
          conditional_grid_limit=max_grid, conditional_path=false,
          fixed_boundaries_exceed_grid=false, pinned_hidden_dates=false)
end

_planning_span(xs) = isempty(xs) ? missing : extrema(xs)
_planning_interval(xs) = isempty(xs) ? missing :
  (median=median(xs), minimum=minimum(xs), maximum=maximum(xs), n=length(xs))

function _sequence_profile(people, times, n)
  unique_people = length(Set(people))
  return (samples=length(times), people=unique_people,
          roster_fraction=n == 0 ? missing : unique_people/n,
          finite_date_span=_planning_span(filter(isfinite,times)),
          entry_date_markers=count(==(-Inf),times))
end

function _household_profile(pop, household)
  household === nothing && return missing
  household in propertynames(pop.risks) || throw(ArgumentError("No roster column named $household"))
  sizes = Dict{Any,Int}()
  for unit in pop.risks[!,household]
    ismissing(unit) && continue
    sizes[unit] = get(sizes,unit,0) + 1
  end
  return (column=household, households=length(sizes), people=sum(values(sizes)),
          size=_planning_interval(collect(values(sizes))))
end

function _source_capacity(r::SourceRates, n, infectious)
  n <= 1 && return 1
  infectious && _has_pairs(r.pair) || return 1
  max_local = n - 1
  if r.candidates !== nothing
    max_local = maximum(length(js) - (i in js) for (i,js) in enumerate(r.candidates))
  else
    sparse = _sparse_pairs(r.pair)
    if sparse !== nothing
      max_local = maximum(count(k -> rowvals(sparse)[k] != i && !iszero(nonzeros(sparse)[k]),
                                nzrange(sparse,i)) for i in 1:n)
    end
  end
  # Allow one origin from outside the roster. This is an upper bound
  # even when outside exposure is zero or the network prior removes it.
  return max_local + 1
end

function _profile_inputs(fit::MCMC{DiseaseGraph}, household)
  p, m = fit.problem, fit.problem.model
  n = length(m.initial)
  visits = NamedTuple[]
  reports = NamedTuple[]
  report_people = Set{Int}()
  report_times = Float64[]
  unclassified = 0
  for (law, data) in _observations(p.law,p.data)
    if law isa VisitSchedule
      push!(visits,(scheduled=length(law.visits), tested_people=length(Set(
                     i for (k,(i,_)) in enumerate(law.visits) if !ismissing(data[k]))),
                    positive=count(x -> x === true,data), negative=count(x -> x === false,data),
                    missed=count(ismissing,data),
                    sensitivity=law.sensitivity isa Real ? law.sensitivity : missing,
                    specificity=law.specificity isa Real ? law.specificity : missing))
    elseif law isa DelayedReports
      union!(report_people,(r.individual for r in data))
      append!(report_times,(r.time for r in data))
      covered = count(x -> !isempty(x),values(law.coverage))
      covered_time = 0.0
      span = m.window[2] - m.window[1]
      for windows in values(law.coverage), (a,b) in windows
        covered_time += (b - a)/span
      end
      push!(reports,(rows=length(data), covered_people=covered,
                     coverage_fraction=covered_time/n,
                     onset_detection=law.detection isa Real ? law.detection : missing,
                     recurrent=law.recurrent, transitions=sort!(collect(law.transitions))))
    else
      unclassified += 1
    end
  end
  samples = m.genetics === nothing ? () : m.genetics.samples
  sequences = _sequence_profile((s.individual for s in samples),[s.time for s in samples],n)
  acquisitions = [r for (e,r) in zip(m.graph.transitions,values(m.rates)) if e.acquisition]
  origins = isempty(acquisitions) || !all(r -> r isa SourceRates,acquisitions) ? missing :
            maximum(r -> _source_capacity(r,n,!isempty(m.graph.infectious)),acquisitions)
  observed = (roster=n, entry_episode_people=count(s -> s in m.graph.episode_states,m.initial),
              entry_infectious=count(s -> s in m.graph.infectious,m.initial),
              fixed_followup_case_count=missing, reported_people=length(report_people),
              report_date_span=_planning_span(report_times), visits=visits, reports=reports,
              unclassified_observation_channels=unclassified, sequences=sequences)
  declared = (window=m.window, change_points=length(m.changes),
              hard_event_windows=length(p.constraints),
              history_event_limit=p.nmax == typemax(Int) ? nothing : p.nmax,
              source_origins_upper_bound=origins, covariates=propertynames(m.population.risks),
              pair_covariates=m.population.distances !== nothing,
              households=_household_profile(m.population,household))
  return observed, declared
end

function _profile_inputs(fit::MCMC{S}, household) where S<:DiseaseStateSequence
  obs, initial, pop = fit.event_observations, fit.starting_states, fit.population
  n = length(initial)
  seq = obs.seq === nothing ? Int[] : findall(x -> x !== nothing,obs.seq)
  observed = (roster=n, entry_episode_people=count(s -> s in (State_E,State_I),initial),
              entry_infectious=count(==(State_I),initial),
              fixed_followup_case_count=count(i -> initial[i] === State_S && isfinite(obs.infection[i]),
                                              eachindex(initial)),
              reported_people=count(isfinite,obs.infection),
              report_date_span=_planning_span(filter(isfinite,obs.infection)),
              visits=(), reports=(), unclassified_observation_channels=0,
              dated_removals=obs.removal === nothing ? 0 : count(isfinite,obs.removal),
              sequences=_sequence_profile(seq,obs.infection[seq],n))
  declared = (window=missing, hard_delay_bounds=fit.event_extents,
              source_origins_upper_bound=n, covariates=propertynames(pop.risks),
              pair_covariates=pop.distances !== nothing, households=_household_profile(pop,household))
  return observed, declared
end

function _pilot_epidemic(h)
  g = h.graph
  infectious = count(s -> s in g.infectious,h.initial)
  peak, previous = infectious, h.window[1]
  dates = Dict{EpisodeID,Float64}()
  people = Set{Int}()
  for e in h
    if e.time != previous
      peak = max(peak,infectious)
      previous = e.time
    end
    edge = transition(g,e.transition)
    infectious += (edge.to in g.infectious) - (edge.from in g.infectious)
    if edge.acquisition
      push!(people,e.individual)
      dates[EpisodeID(e.individual,e.id)] = e.time
    end
  end
  return (cases=length(people), peak=max(peak,infectious), dates=dates)
end

function _pilot_link_profile(links, dates, households)
  introductions = internal = dated = known = within = 0
  interval = 0.0
  for link in links
    source = link.source
    if source === nothing
      introductions += 1
      continue
    end
    internal += 1
    if haskey(dates,source)
      dated += 1
      gap = dates[link.child] - dates[source]
      interval += (gap - interval)/dated
    end
    households === nothing && continue
    a, b = households[source.individual], households[link.child.individual]
    (ismissing(a) || ismissing(b)) && continue
    known += 1
    within += isequal(a,b)
  end
  return (introductions=introductions, internal=internal, dated=dated, interval=interval,
          known=known, within=within)
end

function _planning_pilot(fit, pilot_draws, household, covariate_contrasts)
  cases, episodes, peaks, introductions = Int[], Int[], Int[], Int[]
  internal_links, generation_links, known_household_links = Int[], Int[], Int[]
  durations, origins, intervals = Float64[], Float64[], Float64[]
  household_fractions = Float64[]
  labels = keys(covariate_contrasts)
  contrast_values = NamedTuple{labels}(map(_ -> Float64[],labels))
  pop = fit.model.population
  households = household === nothing ? nothing : pop.risks[!,household]
  for draw in pilot_draws
    h = draw.history
    m = _draw_model(fit, h)
    _check_history(m,h)
    p = _fit_parameters(fit.problem,draw)
    for (name,contrast) in pairs(covariate_contrasts)
      value = contrast(p)
      ismissing(value) && continue
      value isa Real && isfinite(Float64(value)) ||
        throw(ArgumentError("Covariate contrast $name must return a finite real value or missing"))
      push!(getproperty(contrast_values,name),Float64(value))
    end
    epidemic = _pilot_epidemic(h)
    acquisitions = length(epidemic.dates)
    push!(cases,epidemic.cases)
    push!(episodes,acquisitions)
    push!(peaks,epidemic.peak)
    links = draw.sources
    if links !== nothing
      summary = _pilot_link_profile(links,epidemic.dates,households)
      push!(introductions,summary.introductions)
      push!(internal_links,summary.internal)
      push!(generation_links,summary.dated)
      summary.dated > 0 && push!(intervals,summary.interval)
      if households !== nothing
        push!(known_household_links,summary.known)
        summary.known > 0 && push!(household_fractions,summary.within/summary.known)
      end
    end
    acquisitions == 0 && continue
    first_date, last_date = extrema(values(epidemic.dates))
    push!(durations,last_date - first_date)
    if _decomposed(m)
      total = 0.0
      supported = _each_source(m,h,p) do _, logs
        total += length(logs)
        return true
      end
      supported || throw(ArgumentError("A pilot acquisition has no supported origin"))
      push!(origins,total/acquisitions)
    end
  end
  isempty(cases) && return missing
  return (draws=length(cases), followup_cases=_planning_interval(cases),
          acquisitions=_planning_interval(episodes), peak_infectious=_planning_interval(peaks),
          peak_infectious_fraction=_planning_interval(peaks ./ individuals(pop)),
          acquisition_span=_planning_interval(durations),
          mean_origins_per_acquisition=_planning_interval(origins),
          mean_generation_interval=_planning_interval(intervals),
          generation_links=_planning_interval(generation_links),
          introduction_count=_planning_interval(introductions),
          internal_links=_planning_interval(internal_links),
          known_household_links=_planning_interval(known_household_links),
          within_household_fraction=_planning_interval(household_fractions),
          covariate_contrasts=NamedTuple{labels}(map(_planning_interval,values(contrast_values))))
end

"""
    outbreak_profile(fit; pilot_draws=(), household=nothing, covariate_contrasts=(;))

Describe recorded evidence, model declarations, and optional exploratory
draw summaries. The method never reads the fit's initial or saved paths.
Pass separate pilot draws from the same problem. Pilot medians and ranges
summarize the supplied draws for which each quantity exists, with each draw
weighted equally. A summary is `missing` when its quantity is undefined in
every draw. Counting positive-rate candidate
origins evaluates source rates and network-prior support before genetic
scoring. Peak prevalence uses the whole roster and counts infectious people
at entry and after all transitions at each distinct date. The generation
interval is the child's acquisition date minus the parent's acquisition date.
Its mean uses retained links with both dates in follow-up. Follow-up case
counts in graph fits are inferred from the histories. A report records a
qualifying onset, and a positive visit records a test result.

Pass a roster column as `household` to summarize group sizes and the
fraction of retained internal links within a household. Each draw's fraction
uses links with known household membership at both ends. The link counts
report coverage even when a draw has no eligible links. The fraction reflects
source opportunities as well as rates and can depend on shared exposures and
other covariates.

Supply `covariate_contrasts` as a named tuple of functions from fitted
parameters to finite real values or `missing`. For example, if the pair
rate is `base + extra_home * same_household`, use
`(household_rate_ratio = p -> 1 + p.extra_home / p.base,)` with positive
`base`. The ratio compares otherwise identical pairs under that model.
Each contrast is calculated within a draw, so parameters can vary jointly.
"""
function outbreak_profile(fit::MCMC; pilot_draws=(), household::Union{Nothing,Symbol}=nothing,
                          covariate_contrasts::NamedTuple=NamedTuple())
  observed, declared = _profile_inputs(fit,household)
  return (observed=observed, declared=declared,
          pilot=_planning_pilot(fit,pilot_draws,household,covariate_contrasts))
end

function _planning_recommendation(fit::MCMC, capabilities, profile, questions;
                                  path_attempts=nothing,event_batches=nothing,source_proposals=nothing)
  notes = String[]
  n = capabilities.hidden_people
  attempts, batches, proposals = nothing, nothing, nothing
  if capabilities.conditioning === :fixed && n > 0
    # Half as many uniformly selected attempts as hidden people reaches
    # about 39% for large rosters. Each attempt may revisit the whole roster.
    attempts = path_attempts === nothing ? min(16,cld(n,2)) : _path_attempts(fit.problem,path_attempts)
    percent = n == 1 ? 100 : round(Int,100*(-expm1(attempts*log1p(-1/n))))
    count = attempts == 1 ? "one whole-path attempt" : "$attempts whole-path attempts"
    people = n == 1 ? "one hidden person" : "$n hidden people"
    push!(notes,"Use $count per sweep for $people. " *
                "Uniform selection reaches about $percent% per sweep before checking feasibility or acceptance.")
    n > 32 && path_attempts === nothing && push!(notes,"The default caps path work at 16 attempts per sweep. Increase it for more coverage per sweep.")
  elseif fit isa MCMC{<:DiseaseStateSequence}
    batches = event_batches === nothing ? _course_batches(fit) : event_batches
    ncases = profile.observed.fixed_followup_case_count
    count = batches == 1 ? "one date batch" : "$batches date batches"
    cases = ncases == 1 ? "one follow-up case" : "$ncases follow-up cases"
    push!(notes,"The recorded courses fix $cases. The date random walk would use " *
                "$count to limit the number of dates proposed together.")
  end
  if capabilities.sequences && fit isa MCMC{DiseaseGraph}
    bound = profile.declared.source_origins_upper_bound
    pilot = profile.pilot
    typical = ismissing(pilot) ? missing : pilot.mean_origins_per_acquisition
    # Use a corrected auxiliary update when four alternatives and the current
    # choice would require less than half the typical number of tree scores.
    if source_proposals !== nothing
      proposals = source_proposals
      push!(notes,iszero(proposals) ? "You selected full conditional parent draws." :
            "You selected up to $proposals parent proposals per update. Repeated parents count with multiplicity.")
    elseif !ismissing(typical) && typical.median > 10
      proposals = 4
      center = round(typical.median;digits=1)
      push!(notes,"The median pilot draw averaged $center positive-rate origins per acquisition before sequence scoring. " *
                  "Try at most four alternative trees per parent update plus the current tree. " *
                  "The corrected update preserves support and can switch parents less often.")
    else
      push!(notes,"Score every eligible parent for a selected acquisition. " *
                  "The structural bound is $bound origins, including outside exposure.")
      if ismissing(typical)
        push!(notes,"The number of eligible parents is unknown without pilot paths.")
      else
        center = round(typical.median;digits=1)
        push!(notes,"The median pilot draw averaged $center positive-rate origins per acquisition before sequence scoring.")
      end
    end
  end
  if capabilities.sequences && any(q -> q.kind === :source,questions)
    push!(notes,"A conditional parent estimate scores sequence evidence with the rest of the links held fixed.")
  end
  return (path_attempts=attempts, event_batches=batches, source_proposals=proposals, notes=notes)
end
