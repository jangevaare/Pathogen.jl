# Integrate the four-person example without using the simulator or sampler.
# For each tested person, states 0 and 2 are both susceptible. Only state 2
# records a previous acquisition. The two neighbours need only states 0 and 1.
function household_reference(order=12)
  states = vec(collect(Iterators.product(0:2, 0:1, 0:1, 0:2)))
  index = Dict(state => i for (i, state) in enumerate(states))
  function probabilities(outside, contact)
    generator = zeros(length(states), length(states))
    for (i, current) in pairs(states)
      rate = outside + contact * count(==(1), current)
      for person in eachindex(current)
        ill = current[person] == 1
        next = ill ? (person in (1, 4) ? 2 : 0) : 1
        j = index[Base.setindex(current, next, person)]
        jump = ill ? 0.24 : rate
        generator[i,j] += jump
        generator[i,i] -= jump
      end
    end
    local mass = zeros(length(states))
    mass[1] = 1
    for (duration, tested) in ((2.,4), (3.5,1), (5.5,4), (1.,0))
      mass = transpose(exp(generator * duration)) * mass
      tested == 0 && break
      for (i,state) in pairs(states)
        mass[i] *= state[tested] == 1 ? 0.1 : 0.95
      end
    end
    return mass
  end

  # Gamma shape two has density x exp(-x) at unit scale. The eigenvalues
  # and first eigenvector entries give Gauss–Laguerre nodes and weights.
  jacobi = SymTridiagonal(collect(2.0 .* (1:order)), sqrt.((1:order-1) .* (2:order)))
  nodes, vectors = eigen(jacobi)
  weights = vectors[1,:].^2
  mass = zeros(length(states))
  for i in eachindex(nodes), j in eachindex(nodes)
    mass .+= weights[i] * weights[j] .* probabilities(0.03 * nodes[i], 0.06 * nodes[j])
  end
  mass ./= sum(mass)
  ever(person) = sum(mass[i] for (i,state) in pairs(states) if state[person] != 0)
  counts = [sum(mass[i] for (i,state) in pairs(states)
                if (state[1] != 0) + (state[4] != 0) == n) for n in 0:2]
  return (; counts, independent=ever(1) * ever(4))
end

@testset "Count missed infections together in one household" begin
  reference = household_reference()
  @test reference.counts ≈ [0.46125, 0.29634, 0.24241] atol=2e-5
  @test reference.independent ≈ 0.1521 atol=1e-4
end
