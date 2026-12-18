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
  at_jump = initial * exp(pre * (stop/3)) * negative * exp(pre * (u - stop/3)) * known_jump
  finish = exp(after * (stop - u)) * negative
  w = at_jump * finish
  acquired = 1 - w[1] / sum(w)
  # The first acquisition has an internal parent with probability 2/3
  # if it occurs after u. Before u the only possible source is external.
  after_u = (at_jump[1] * sum(finish[1, :]) - w[1]) / sum(w)
  to_other = (2/3) * at_jump[2] * sum(finish[2, :]) / sum(w)

  # For A1 -> B1 -> A2, A must still be in its first episode at u.
  # Drop paths with a second acquisition before u. After u, follow A in
  # states I1, S after I1, I after success, S after success. A second
  # acquisition from outside leaves this system without reaching success.
  pre_first = copy(pre)
  pre_first[3, 2] = 0.0
  at_first = initial * exp(pre_first * (stop/3)) * negative *
             exp(pre_first * (u - stop/3)) * known_jump
  via_other = [-0.5 0.5 0.0 0.0; 0.0 -1.5 1.0 0.0;
                0.0 0.0 -0.5 0.5; 0.0 0.0 1.5 -1.5]
  success = exp(via_other * (stop - u)) * [0.0, 0.0, 1 - sensitivity, 0.9]
  return_chain = (2/3) * at_first[2] * success[1] / sum(w)

  # The upper-right block integrates the expected reward earned along
  # paths with the same evidence. Time never infected gives min(first,T).
  # Each off-diagonal transition earns one unit in the jump-count check.
  function expectation(reward)
    # Concatenating a Diagonal can produce a sparse matrix on Julia 1.1.
    extend(q) = [q Matrix(reward(q)); zeros(3, 3) q]
    mark(d) = Diagonal(repeat(diag(d), 2))
    v = [initial zeros(1, 3)] * exp(extend(pre) * (stop/3)) * mark(negative) *
        exp(extend(pre) * (u - stop/3)) * mark(known_jump) *
        exp(extend(after) * (stop - u)) * mark(negative)
    return sum(v[4:6]) / sum(w)
  end
  censored = expectation(q -> Diagonal([1.0, 0.0, 0.0]))
  events = expectation(q -> q - Diagonal(diag(q)))
  return (acquired=acquired, infectious=w[2] / sum(w), events=events, censored=censored,
          first_time=(censored - (1 - acquired) * stop) / acquired,
          from_other=(2/3) * after_u / acquired, to_other=to_other,
          return_chain=return_chain)
end
