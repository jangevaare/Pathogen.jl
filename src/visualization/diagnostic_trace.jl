struct _DiagnosticTrace{D<:NamedTuple, R<:AbstractVector}
  draws::D
  rows::R
  quantities::Vector{Int}
  has_finite_draws::BitVector
  warmup::Int
end

function _diagnostic_trace_index(names, quantity)
  index = findfirst(==(String(quantity)), names)
  index === nothing && throw(ArgumentError("Unknown diagnostic quantity $quantity"))
  return index
end

"""
    diagnostic_trace(mcmc; warmup=0, quantities=nothing, thin=1, event_ids=(),
                     parents=(), custom=NamedTuple(), prior_only=(), graph=false)
    diagnostic_trace(draws; warmup=0, quantities=nothing, thin=1)

Pass the result to `plot` to overlay all chains, one panel per quantity,
with independent y axes. `draws` is the result of [`diagnostic_draws`](@ref).
By default the panels show sampled and prior-only quantities with finite
plotted values. Select panels in order by name, for example
`quantities=("log_posterior", :mean_infection_time)`. Explicit selection can
include structural or initial values and quantities with no finite draws.

The x axis uses completed sweep numbers. A dashed line between sweeps
`warmup` and `warmup + 1` marks the end of warmup when that boundary lies
within the supplied draws. The MCMC overload includes warmup sweeps and
excludes the initialization row. For previously extracted draws, `warmup`
still refers to the original sweep numbers. `thin` controls only which
points are plotted, starting at the first supplied sweep of each chain.

```julia
plot(diagnostic_trace(mcmc; warmup=1000, thin=5, graph=true,
    quantities=("mean_infection_time", "largest_cluster_size", "log_posterior")))
```
"""
function diagnostic_trace(mcmc::MCMC; warmup::Integer=0, quantities=nothing, thin::Integer=1,
                          event_ids=(), parents=(), custom::NamedTuple=NamedTuple(),
                          prior_only=(), graph::Bool=false)
  draws = diagnostic_draws(mcmc; event_ids=event_ids, parents=parents, custom=custom,
                            prior_only=prior_only, graph=graph)
  return diagnostic_trace(draws; warmup=warmup, quantities=quantities, thin=thin)
end

function diagnostic_trace(draws::NamedTuple; warmup::Integer=0, quantities=nothing, thin::Integer=1)
  warmup >= 0 || throw(ArgumentError("warmup must be nonnegative"))
  thin > 0 || throw(ArgumentError("thin must be positive"))

  rows = [1:Int(thin):length(sweeps) for sweeps in draws.sweeps]
  if quantities === nothing
    selected = findall(role -> role in (:sampled, :prior_only), draws.roles)
  else
    names = quantities isa Union{AbstractString, Symbol} ? (quantities,) : quantities
    selected = Int[_diagnostic_trace_index(draws.names, name) for name in names]
  end
  has_finite_draws = BitVector([
    any(!ismissing(value) && isfinite(value) for (values, indices) in zip(draws.values, rows)
        for value in view(values, indices, quantity)) for quantity in selected
  ])
  if quantities === nothing
    selected = selected[has_finite_draws]
    has_finite_draws = trues(length(selected))
  end
  isempty(selected) && throw(ArgumentError("No quantities to plot"))
  return _DiagnosticTrace(draws, rows, selected, has_finite_draws, Int(warmup))
end

@recipe function f(trace::_DiagnosticTrace)
  draws = trace.draws
  panel_count = length(trace.quantities)
  nrows = round(Int, sqrt(panel_count))
  ncolumns = cld(panel_count, nrows)
  layout --> panel_count
  link --> :x
  size --> (max(520, 350 * ncolumns), 240 * nrows)
  xguide --> "Completed sweep"
  guidefontsize --> 8
  titlefontsize --> 10
  tickfontsize --> 8
  legendfontsize --> 8
  linewidth --> 1
  linealpha --> 0.8

  warmup = trace.warmup
  show_boundary = warmup > 0 &&
    minimum(first, draws.sweeps) <= warmup < maximum(last, draws.sweeps)
  legend_panel = findfirst(trace.has_finite_draws)
  for (panel, quantity) in enumerate(trace.quantities)
    show_legend = panel == legend_panel
    panel_title = replace(draws.names[quantity], '_' => ' ')
    parent = match(r"^parent_([0-9]+)_to_([0-9]+)$", draws.names[quantity])
    # A user-defined scalar can share the same naming convention.
    if parent !== nothing && any(!ismissing(v) && isfinite(v) && !(v in (0,1))
                                 for chain in draws.values for v in view(chain, :, quantity))
      parent = nothing
    end
    if parent !== nothing
      source, recipient = parent.captures
      panel_title = source == "0" ? "Outside source for $recipient" : "Source $source for $recipient"
    end
    role = draws.roles[quantity]
    if role != :sampled
      panel_title *= " (" * replace(String(role), '_' => ' ') * ")"
    end
    if !trace.has_finite_draws[panel]
      panel_title *= " (no finite plotted draws)"
    end

    for (chain, id) in enumerate(draws.chains)
      indices = trace.rows[chain]
      sweeps = draws.sweeps[chain][indices]
      values = [ismissing(v) || !isfinite(v) ? NaN : Float64(v)
                for v in view(draws.values[chain], indices, quantity)]
      @series begin
        subplot := panel
        title --> panel_title
        legend --> (show_legend ? :best : false)
        label := (show_legend ? "Chain $id" : "")
        seriescolor := chain
        seriestype := :path
        if parent !== nothing
          # An automatic scale for a constant one can run from one to two.
          # Show both possible indicator values even for a frozen parent.
          ylims := (-0.05, 1.05)
          yticks := [0, 1]
        end
        if length(values) == 1 || any(isnan, values)
          markershape --> :circle
          markersize --> 2
        end
        sweeps, values
      end
    end

    if show_boundary
      @series begin
        subplot := panel
        title --> panel_title
        legend --> (show_legend ? :best : false)
        primary := show_legend
        label := (show_legend ? "End of warmup" : "")
        seriestype := :vline
        linecolor := :gray
        linestyle := :dash
        linewidth := 1
        if parent !== nothing
          ylims := (-0.05, 1.05)
          yticks := [0, 1]
        end
        [warmup + 0.5]
      end
    end
  end
  nothing
end
