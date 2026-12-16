# An independent calculation for the interacting SIS example. The known
# person acquires once at u and stays infectious. The hidden person's
# states are never infected, infectious, and susceptible after an episode.
# Multiply the forward weights by the likelihood of the known path. Before
# u the second person's survival depends on the hidden state, and its jump
# rate at u depends on that same state. After u it has constant removal rate.
function interaction_oracle(u, sensitivity; stop=log(4.0))
  0 < stop/3 < u < stop || throw(ArgumentError("Expected the known acquisition after visit 1"))
  before = [-0.5 0.5 0.0; 0.0 -0.5 0.5; 0.0 0.5 -0.5]
  after = [-1.5 1.5 0.0; 0.0 -0.5 0.5; 0.0 1.5 -1.5]
  known_jump = Diagonal([0.5, 1.5, 0.5])
  negative = Diagonal([0.9, 1 - sensitivity, 0.9])
  # The known person's tests and post-jump survival are common constants.
  pre = before - known_jump
  initial = [1.0 0.0 0.0]
  w = initial * exp(pre * (stop/3)) * negative * exp(pre * (u - stop/3)) *
      known_jump * exp(after * (stop - u)) * negative
  return (acquired=1 - w[1] / sum(w), infectious=w[2] / sum(w))
end
