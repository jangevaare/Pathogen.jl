"""
    observe([rng,] fit, draw[, law])
    observe([rng,] fit, draw, samples; seq_len, sequence_type=RNASeq)

Replicate measurements conditional on a fitted history and its parameters.
With a visit or reporting law, the result has the same `.data` format as
`observe(simulation, law)`. For example, compare the number of positive
tests across posterior replicates with the observed count. A one-pass
`EventExtents` specifies hard bounds. Supply a reporting or testing law
when generating replicate observations from that fit.

For sequences, supply a vector of [`SequenceSample`](@ref)s with collection
dates and no bases. The result is [`GeneticData`](@ref). The fitted links
and substitution parameters determine which tree and clock to use.
These checks hold the epidemic path fixed within each draw.
"""
function observe(rng::AbstractRNG, fit::MCMC, d::Union{HistoryDraw,EpidemicState},
                 law=fit.model.observations)
  (law === nothing || law isa EventExtents) &&
    throw(ArgumentError("Supply a probability law to generate measurements"))
  s = d isa HistoryDraw ? d.state : d
  h = s.history
  m = _draw_model(fit,h)
  _check_history(m,h)
  p = _fit_parameters(fit.problem,s)
  return HistoryObservations(_model_with(fit.model;window=h.window),law,observe(rng,h,law,p))
end

function observe(rng::AbstractRNG, fit::MCMC, d::Union{HistoryDraw,EpidemicState},
                 samples::AbstractVector{SequenceSample}; kwargs...)
  fit.model isa EpidemicModel{PhyloILM} || throw(ArgumentError("Use a PhyloILM for sequences"))
  s = d isa HistoryDraw ? d.state : d
  h = s.history
  _check_history(_draw_model(fit,h),h)
  p = _fit_parameters(fit.problem,s)
  return _observe_sequences(rng, fit.model.genetics, h, s.transmissions, p, samples; kwargs...)
end

observe(fit::MCMC,d::Union{HistoryDraw,EpidemicState},args...;kwargs...) =
  observe(_default_rng(),fit,d,args...;kwargs...)
