# The one-pass API uses roster indices for samples, the onset report as
# collection date, and -Inf for samples already present at entry.
function _legacy_samples(dates::AbstractVector)
  return _ordered_samples(SequenceSample(i, i, dates[i]) for i in eachindex(dates)
                          if !isnan(dates[i]))
end

function _legacy_samples(obs::EventObservations)
  obs.seq === nothing && return _legacy_samples(obs.infection)
  return _ordered_samples(SequenceSample(i, i, obs.infection[i], obs.seq[i])
                          for i in eachindex(obs.seq) if obs.seq[i] !== nothing)
end

_tree_start_time(events::Events, dates) = _tree_start_time(History(events), dates)

function _legacy_genealogy(events, observations, network; strict=true)
  dates = observations isa EventObservations ? observations.infection : observations
  length(dates) == individuals(events) ||
    throw(DimensionMismatch("Observation dates must match the roster"))
  h = History(events)
  samples = _legacy_samples(observations)
  links = _episode_links(h, network)
  build = strict ? _checked_genealogy : _genealogy
  parts = build(h, links, samples, :legacy)
  parts === nothing && return nothing, samples
  part = first(parts)
  introductions = length(part.tree.nodes[1].out)
  if introductions > 1
    @warn "Current support is intended for a single initial event with no external exposures" ExternalExposures=introductions
  end
  return part, samples
end

"""
    generate(Tree, events, observations, network)

One-pass tree and sample node IDs in roster order. A vector of report
dates includes every dated person. With sequence observations, omit
reports that have no sequence. For recurrent infections and independently
dated samples use [`genealogy`](@ref).
"""
function generate(::Type{Tree}, events::Events{S},
                  observations::Union{AbstractVector{<:Real},EventObservations{S}},
                  network::TransmissionNetwork) where S
  part, _ = _legacy_genealogy(events, observations, network)
  leaves = Union{Nothing,Int}[get(part.leaves, i, nothing) for i in 1:individuals(events)]
  return part.tree, leaves
end

function _legacy_sequence_part(events, observations, network)
  # A legal date proposal under the hard bounds can still precede
  # its ancestor or put an acquisition after sample collection.
  part, samples = _legacy_genealogy(events, observations, network; strict=false)
  part === nothing && return nothing, nothing
  isempty(samples) && throw(ArgumentError("PhyloILM requires at least one sequence"))
  sequences = _alignment(samples, typeof(first(samples).sequence))
  return part, sequences
end

function _sequence_data(events, observations, network)
  part, sequences = _legacy_sequence_part(events, observations, network)
  part === nothing && return nothing, nothing
  return part.tree, _leaf_sequences(part, sequences)
end
