# Run from the folder containing uk_pcr_pairs.csv. Time is measured in days.
# The four states in increasing order are 00, 10, 01 and 11.
d <- read.csv("uk_pcr_pairs.csv")
stopifnot(sum(d$households) == 39)
start <- with(d, 1L + initial_index_pcr + 2L * initial_contact_pcr)
end <- with(d, 1L + final_index_pcr + 2L * final_contact_pcr)

generator <- function(beta, outside=0.005, clear=0.20) {
  both <- outside + beta
  Q <- rbind(c(0, outside, outside, 0), c(clear, 0, 0, both),
             c(clear, 0, 0, both),     c(0, clear, clear, 0))
  diag(Q) <- -rowSums(Q)
  Q
}

panel <- function(beta) {
  Q <- generator(beta)
  ll <- 0
  for (day in unique(d$elapsed_days)) {
    at <- d$elapsed_days == day
    P <- as.matrix(expm::expm(Q * day))
    ll <- ll + sum(d$households[at] * log(P[cbind(start[at], end[at])]))
  }
  ll
}

# Integrate over the extra rate under an exponential prior. The fixed
# offset in the exponent cancels when we divide the two integrals.
base <- panel(0)
average <- function(scale) {
  weight <- Vectorize(function(u) exp(panel(u*scale) - base - u))
  norm <- integrate(weight, 0, Inf, rel.tol=1e-8)$value
  scale * integrate(function(u) u * weight(u), 0, Inf, rel.tol=1e-8)$value / norm
}
cat("expm", as.character(packageVersion("expm")), "\n")
cat("log likelihood at 0 and 0.02 per day\n")
print(c(base, panel(0.02)), digits=12)
cat("Posterior mean for prior means 0.02 and 0.10 per day\n")
print(vapply(c(0.02, 0.10), average, 0.0), digits=12)

# One household went from PN on day 0 to NN on day 8.
# Calculate each probability conditional on that observed change.
contact <- function(beta) {
  Q <- generator(beta)
  P <- as.matrix(expm::expm(4 * Q))
  endpoint <- (P %*% P)[2, 1]
  on_day4 <- sum(P[2, 3:4] * P[3:4, 1]) / endpoint

  # Keep only paths that have never entered a contact-positive state.
  # Preserve the exit terms on the diagonal, so lost paths lose mass.
  before <- Q[1:2, 1:2]
  never <- expm::expm(8 * before)[2, 1] / endpoint

  # Add back only paths where the partner explains the first appearance.
  # A move from PN to PP at rate beta starts the ordinary process in PP.
  H <- matrix(0, 6, 6)
  H[1:2, 1:2] <- before
  H[2, 6] <- beta
  H[3:6, 3:6] <- Q
  partner <- expm::expm(8 * H)[2, 3] / endpoint
  c(ever=1-never, on_day4=on_day4, partner=partner)
}

# Average over the posterior rate from all 39 pairs. The likelihood of
# this household is already part of panel(), including its second swab.
contact_summary <- function(scale) {
  weight <- function(u) exp(panel(u*scale) - base - u)
  norm <- integrate(Vectorize(weight), 0, Inf, rel.tol=1e-8)$value
  answer <- vapply(names(contact(0)), function(name) {
    f <- function(u) weight(u) * contact(u*scale)[[name]]
    integrate(Vectorize(f), 0, Inf, rel.tol=1e-8)$value / norm
  }, 0.0)
  c(answer, given=unname(answer["partner"] / answer["ever"]))
}

print(rbind(narrow=contact_summary(0.02), wider=contact_summary(0.10)), digits=9)
