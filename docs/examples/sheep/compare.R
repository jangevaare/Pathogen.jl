# Run from the folder containing the derived interval data.
# One transition matrix per elapsed time, conditional on the first visit.
d <- read.csv("intervals.csv")
first <- d[!duplicated(d$animal), ]
visits <- rbind(
  data.frame(id=first$animal, year=first$start_day / 365.25, state=first$start_positive + 1L),
  data.frame(id=d$animal, year=d$end_day / 365.25, state=d$end_positive + 1L)
)
visits <- visits[order(visits$id, visits$year), ]
stopifnot(nrow(visits)==617L, length(unique(visits$id))==131L)
Q <- matrix(c(0,0.5,1,0), nrow=2, byrow=TRUE)
diag(Q) <- -rowSums(Q)
fixed <- msm::msm(state ~ year, subject=id, data=visits, qmatrix=Q, fixedpars=TRUE)
fit <- msm::msm(state ~ year, subject=id, data=visits, qmatrix=Q,
                control=list(reltol=1e-12, maxit=1000))
cat("msm", as.character(packageVersion("msm")), "\n")
print(msm::qmatrix.msm(fit), digits=10)
print(fixed$minus2loglik / -2, digits=15)
print(fit$minus2loglik / -2, digits=15)
stopifnot(abs(-fixed$minus2loglik/2 + 240.369130268506) < 1e-7)
stopifnot(abs(-fit$minus2loglik/2 + 237.515647074291) < 1e-7)
p <- msm::pmatrix.msm(fit, t=1, ci="none")
print(p, digits=10)
q <- msm::qmatrix.msm(fit, ci="none")
days <- with(d, end_day[start_positive == 0 & end_positive == 0] -
                start_day[start_positive == 0 & end_positive == 0])
p00 <- vapply(days, function(day) msm::pmatrix.msm(fit, t=day/365.25,
                                               ci="none")[1,1], numeric(1))
print(mean(1-exp(-q[1,2] * days/365.25)/p00), digits=10)
