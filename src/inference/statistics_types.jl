# Each sweep gets new counters. No later proposal can change an earlier record.
mutable struct _BlockStats
  proposals::Int
  accepted::Int
  support_failures::Int
  draws::Int
  changes::Int
  likelihood_calls::Int
  sequence_calls::Int
  seconds::Float64
  sizes::Vector{Int}
  info::NamedTuple
end
_BlockStats() = _BlockStats(0, 0, 0, 0, 0, 0, 0, 0.0, Int[], NamedTuple())

mutable struct _SweepStats
  iteration::Int
  joint::Bool
  risk::_BlockStats
  events::_BlockStats
  network::_BlockStats
  substitution::_BlockStats
  changed_parents::Int
  changed_edges::Int
  finite_times::Int
  changed_times::Int
end
_SweepStats(iteration, joint) = _SweepStats(iteration, joint, _BlockStats(),
    _BlockStats(), _BlockStats(), _BlockStats(), 0, 0, 0, 0)
