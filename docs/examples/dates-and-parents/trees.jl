module FixedTrees

using Pathogen
using DataFrames, PhyloModels

# Newick for this study. Tip labels use sample IDs so that two samples
# from the same host would still have different names. Keep times in days.
function newick(part)
  tree = part.tree
  names = Dict(node => "s$id" for (id,node) in part.leaves)
  function visit(node, elapsed)
    branches = tree.nodes[node].out
    if isempty(branches)
      return names[node], elapsed
    elseif length(branches) == 1
      edge = tree.branches[only(branches)]
      return visit(edge.target, elapsed + edge.length)
    end
    children = String[]
    for id in branches
      edge = tree.branches[id]
      child, days = visit(edge.target, edge.length)
      push!(children, string(child, ":", days))
    end
    return "(" * join(children, ",") * ")", elapsed
  end
  # A stem shared by every sample has no effect under stationary JC69.
  text, _ = visit(1, 0.0)
  return text * ";"
end

# Compare initialization and the last saved tree from each chain.
function table(fit)
  rows = DataFrame(chain=Int[], sweep=Int[], clock=Float64[],
                   log_likelihood=Float64[], tree=String[])
  for (i,chain) in enumerate(fit.markov_chains)
    for j in unique([1, length(chain.draws)])
      draw = chain.draws[j]
      part = only(genealogy(fit.problem.model, draw))
      @assert length(part.leaves) == 30
      score = logtarget(fit, draw.state; components=true).components.genetic
      @assert isapprox(draw.components.genetic, score; atol=1e-8, rtol=0.0)
      push!(rows, (i, chain.saved_sweeps[j], draw.parameters.clock, score, newick(part)))
    end
  end
  return rows
end

end
