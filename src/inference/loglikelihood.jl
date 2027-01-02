# The conditional probability can underflow before taking its logarithm.
function _first_jump(rate, total)
  fraction = rate / total
  return fraction < floatmin(Float64) ? log(rate) - log(total) : log(fraction)
end
