# A completely observed SIR outbreak. The first person is infectious at entry.
W <- matrix(1, 4, 4) - diag(4)
data <- EpiILMCT::as.epidat(type="SIR", kerneltype="network", network=W,
  network.type="random", id.individual=1:4, inf.time=c(0,1,2,Inf),
  rem.time=c(3,4,6,Inf))
for (beta in c(0.2,0.8)) for (gamma in c(0.5,0.1)) for (epsilon in c(0,0.1)) {
  ll <- EpiILMCT::loglikelihoodepiILM(data, control.sus=list(beta,matrix(1,4,1),1),
                                      delta=c(1,gamma), spark=epsilon)
  expected <- log(beta+epsilon) + log(2*beta+epsilon) - 14*beta - 9*epsilon +
              3*log(gamma) - 10*gamma
  stopifnot(abs(ll-expected) < 1e-10)
  print(c(beta=beta, gamma=gamma, epsilon=epsilon, loglik=ll), digits=12)
}
