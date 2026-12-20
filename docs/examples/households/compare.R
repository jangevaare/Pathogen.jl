# Run from the folder containing uk_pcr_pairs.csv. Time is measured in days.
# The four states in increasing order are 00, 10, 01 and 11.
d <- read.csv("uk_pcr_pairs.csv")
stopifnot(sum(d$households) == 39)
start <- with(d, 1L + initial_index_pcr + 2L * initial_contact_pcr)
end <- with(d, 1L + final_index_pcr + 2L * final_contact_pcr)

panel <- function(beta, outside=0.005, clear=0.20) {
  both <- outside + beta
  Q <- rbind(c(0, outside, outside, 0), c(clear, 0, 0, both),
             c(clear, 0, 0, both),     c(0, clear, clear, 0))
  diag(Q) <- -rowSums(Q)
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
