# These hues remain distinguishable with common forms of colour blindness.
# Pair colour with text and shape, especially for the two ends of a link.
const PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#777777")
colour(i::Integer) = PALETTE[mod1(i, length(PALETTE))]
percentage(p) = ismissing(p) ? "undefined" : string(round(100p; digits=1), "%")
