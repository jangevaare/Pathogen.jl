# Experimental SIR benchmark. Use the observed sequences to choose among
# independent draws of one person's infection date and source together.
isdefined(@__MODULE__, :run_suite) || include("run.jl")
include("graft.jl")

struct GuidedInfections <: Pathogen.AbstractEventUpdate
    regular::SIRTimeGibbs
    attempts::Int
    candidates::Int
    joint_check::Bool
    function GuidedInfections(regular; attempts=4, candidates=64, joint_check=false)
        attempts > 0 && candidates >= 2 || throw(ArgumentError("Need attempts and at least two candidates"))
        new(regular, attempts, candidates, joint_check)
    end
end

function Pathogen._check_events(move::GuidedInfections, m, network)
    network isa ParentMove && m.substitution_model === JC69abs ||
        throw(ArgumentError("The guide is specific to PhyloILM with JC69abs"))
    Pathogen._check_events(move.regular, m, network)
end

Pathogen._event_plan(rng, move::GuidedInfections, e, states) =
    Pathogen._event_plan(rng, move.regular, e, states)

# Between successive knots no source can enter or leave the risk set.
# The selected source has a constant jump rate w[j,i] on that segment.
function _pool_rate(e, rates, i, t)
    total = 0.0
    for j in eachindex(e.infection)
        if j != i && e.infection[j] < t < Pathogen._until_time(e.removal[j])
            total += rates.pair[j,i]
        end
    end
    return total
end

# An ordinary midpoint can round onto one endpoint of a very short
# segment. The admissible set is constant on the *open* segment.
function _segment_rate(e, rates, i, anchor, segment)
    total = 0.0
    for j in eachindex(e.infection)
        if j != i && e.infection[j] - anchor <= segment.left &&
                    Pathogen._until_time(e.removal[j]) - anchor >= segment.right
            total += rates.pair[j,i]
        end
    end
    isfinite(total) || error("Nonfinite total source rate")
    return total
end

function _pool_source(rng, e, rates, i, t, total)
    u = rand(rng) * total
    for j in eachindex(e.infection)
        if j != i && e.infection[j] < t < Pathogen._until_time(e.removal[j])
            u -= rates.pair[j,i]
            u < 0 && return j
        end
    end
    return nothing
end

# Remove the current incoming edge. Hold the earliest date fixed because
# it also dates the initial case's genome. Anchor the line at a fixed
# interior point so both directions build the same proposal.
function _pool_line(e, network, rates, extents, obs, i)
    t = e.infection[i]
    isfinite(t) || return nothing
    children = Pathogen._children(network)
    start = Inf
    for k in eachindex(e.infection)
        if k != i && isfinite(e.infection[k])
            start = min(start, e.infection[k])
            e.infection[k] == t && return nothing
        end
        if isfinite(e.removal[k])
            start = min(start, e.removal[k])
            e.removal[k] == t && return nothing
        end
    end
    lo = max(start, obs.infection[i] - extents.infection[2])
    hi = min(obs.infection[i] - extents.infection[1], Pathogen._until_time(e.removal[i]))
    for k in children[i]
        hi = min(hi, e.infection[k])
    end
    lo < t < hi || return nothing
    anchor = lo + (hi-lo)/2
    lo < anchor < hi && t != anchor || return nothing
    base = copy(e)
    base.infection[i] = anchor
    n = length(e.infection)
    line = Pathogen._sir_line!(Pathogen._SIRLine(n), rates, base, extents, obs,
                               TransmissionNetwork(n), children, [i], (lo-anchor, hi-anchor))
    # Supply the missing jump factor in each segment. Conditional on the
    # new date, draw its incoming parent using the same rates.
    kept = 0
    for seg in line.segments
        total = _segment_rate(base, rates, i, anchor, seg)
        total == 0 && continue
        mass = Pathogen._add_rate(seg.logmass, log(total))
        kept += 1
        line.segments[kept] = Pathogen._SIRSegment(seg.left, seg.right, seg.slope, mass)
    end
    kept > 0 || error("No eligible sources for a current finite infection")
    resize!(line.segments, kept)
    return (; anchor, lo, hi, line)
end

function _pool_draw(rng, e, rates, i, proposal)
    shift = Pathogen._sir_displacement(rng, proposal.line)
    iszero(shift) && return nothing
    t = proposal.anchor + shift
    proposal.lo < t < proposal.hi && t != proposal.anchor || return nothing
    # Do not introduce exact ties in the clean, continuously timed fixture.
    for k in eachindex(e.infection)
        (k != i && t == e.infection[k] || t == e.removal[k]) && return nothing
    end
    total = _pool_rate(e, rates, i, t)
    total > 0 || return nothing
    j = _pool_source(rng, e, rates, i, t, total)
    return j === nothing ? nothing : (j,t)
end

function _pick_slot(rng, scores)
    best = maximum(scores)
    u = rand(rng) * sum(x -> exp(x - best), scores)
    for k in eachindex(scores)
        u -= exp(scores[k] - best)
        u < 0 && return k
    end
    return argmax(scores)
end

_guide_logratio(old, proposed, old_guide, new_guide) = (proposed-old) - (new_guide-old_guide)

function _guide_proposal(rng, m, e, net, substitution, rates, i, candidates, buffers)
    point = _pool_line(e, net, rates, m.event_extents, m.event_observations, i)
    point === nothing && return :skipped
    pairs = Vector{Tuple{Int,Float64}}(undef, candidates)
    pairs[1] = (Pathogen._source(i, net), e.infection[i])
    for k in 2:candidates
        pair = _pool_draw(rng, e, rates, i, point)
        pair === nothing && return :skipped
        pairs[k] = pair
    end
    # Including the old pair makes the selection reversible for the
    # epidemic conditional times the guide, even for an imperfect guide.
    g = graft_guide(m, e, net, substitution, i, buffers)
    scores = [graft_score(g, j, t) for (j,t) in pairs]
    all(isfinite, scores) || error("Expected finite JC69 guide scores")
    k = _pick_slot(rng, scores)
    pairs[k] == pairs[1] && return :incumbent
    j, t = pairs[k]
    events = copy(e)
    events.infection[i] = t
    parents = [Pathogen._diagnostic_parent(net, id) for id in eachindex(e.infection)]
    parents[i] = j
    network = Pathogen._parents_network(parents)
    return (; events, network, guide_delta=scores[k]-scores[1], source_changed=(j != pairs[1][1]))
end

# Select each recipient independently from the same fixed list. A path
# and its reversal have equal scan probabilities. Each pool contributes
# its own guide ratio, evaluated on the intermediate dates and parents.
function _guide_path!(rng, m, s, rates, ids, steps, candidates, stats, buffers)
    events, network = s.events, s.network
    skipped = incumbent = changed = sources = 0
    delta = 0.0
    for _ in 1:steps
        proposal = _guide_proposal(rng, m, events, network, s.substitution, rates,
                                   rand(rng, ids), candidates, buffers)
        if proposal === :skipped
            skipped += 1
        elseif proposal === :incumbent
            incumbent += 1
        else
            delta += proposal.guide_delta
            events, network = proposal.events, proposal.network
            sources += proposal.source_changed
            changed += 1
        end
    end
    changed == 0 && return (; skipped, incumbent, changed, sources, error=0.0)
    stats.proposals += 1
    push!(stats.sizes, changed)
    # Only the final path endpoint needs a full sequence evaluation.
    # A rejection leaves all previous accepted buffers intact.
    seq = Pathogen._sequence_score(m, events, network, s.substitution, stats)
    correction = _guide_logratio(s.sequence, seq, 0.0, delta)
    if isfinite(seq) && log(rand(rng)) <= correction
        s.network, s.events, s.sequence = network, events, seq
        stats.accepted += 1
        stats.changes += 1
    else
        stats.support_failures += !isfinite(seq)
        changed = sources = 0
    end
    return (; skipped, incumbent, changed, sources, error=abs(correction))
end

function Pathogen._events!(rng, s, w, move::GuidedInfections, network, plan, stats)
    Pathogen._events!(rng, s, w, move.regular, network, plan, stats)
    isempty(first(plan)) && return
    m, block = w.model, stats.events
    rates = Pathogen._sir_rates(m.risk_functions, s.risk, m.population, s.events, w.cache)
    all(iszero, rates.sparks) && count(==(-Inf), s.events.infection) == 1 ||
        error("Expected one initial source and zero outside hazard")
    # Reuse storage only. Every recipient needs a fresh forest and all
    # its messages, even if the previous proposal was rejected.
    buffers = _graft_buffers(s.events, m.event_observations)
    changed = sources = skipped = incumbent = 0
    largest = 0.0
    before = block.proposals, block.accepted
    steps = move.joint_check ? move.attempts : 1
    for _ in 1:(move.attempts ÷ steps)
        result = _guide_path!(rng, m, s, rates, first(plan), steps, move.candidates, block, buffers)
        skipped += result.skipped
        incumbent += result.incumbent
        changed += result.changed
        sources += result.sources
        largest = max(largest, result.error)
    end
    if changed > 0
        ll, tr, ids = Pathogen._replay!(w, s.risk, s.events, block)
        s.epidemic = ll + Pathogen.logprior(s.risk, m.risk_priors)
        s.terms = Pathogen._parent_terms(m, s.network, tr, ids)
        isfinite(s.epidemic + sum(s.terms)) || error("Guided move left the joint support")
        w.rates_current = true
    end
    block.info = merge(block.info, (; guide_attempts=move.attempts, guide_skipped=skipped,
        guide_scores=(move.attempts-skipped)*move.candidates,
        guide_incumbent=incumbent, guide_changed=changed, guide_sources=sources,
        guide_checks=block.proposals-before[1], guide_accepted=block.accepted-before[2],
        max_guide_error=largest))
end

function guided_configuration(f, name)
    startswith(name, "guide") || return configuration(f, name)
    m = match(r"^guide(\d+)x(\d+)(_path)?(?:_parents(\d+))?(?:_exchange(\d+))?$", name)
    m === nothing && error("Expected guideATTEMPTSxCANDIDATES[_path][_parentsN][_exchangeN]")
    attempts, candidates = parse.(Int, m.captures[1:2])
    joint_check = m.captures[3] !== nothing
    proposals = m.captures[4] === nothing ? 1 : parse(Int, m.captures[4])
    exchanges = m.captures[5] === nothing ? 0 : parse(Int, m.captures[5])
    regular = SIRTimeGibbs(link_rate=1.0, infection_window=0.5, reversals=80)
    return EpidemicSampler(event_times=GuidedInfections(regular; attempts, candidates, joint_check),
                           transmission_network=ParentMove(; proposals, exchanges))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) >= 4 || error("Expected OUTPUT TOTAL_SWEEPS ATTEMPTS SAMPLER...")
    run_suite(ARGS[1], :phylo, parse(Int,ARGS[2]), parse(Int,ARGS[3]), ARGS[4:end];
              configure=guided_configuration)
end
