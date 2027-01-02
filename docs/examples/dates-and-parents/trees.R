# Run in this directory after saving the Julia trees in output/trees.csv.
library(phangorn)
sites <- read.csv("patterns.csv", stringsAsFactors=FALSE)
trees <- read.csv("output/trees.csv", stringsAsFactors=FALSE)
bases <- do.call(cbind, strsplit(sites$pattern, "", fixed=TRUE))
rownames(bases) <- paste0("s", seq_len(nrow(bases)))
dna <- bases[, rep(seq_len(ncol(bases)), times=sites$n)]
stopifnot(all(dim(dna) == c(30, 10000)))
data <- phyDat(dna, type="DNA")

# A second calculation for these unambiguous DNA sequences. Keep time
# in days here. Each column records one pattern. The four rows are the
# four possible bases at the parent end of a branch.
direct_JC <- function(tree, clock) {
  tree <- ape::reorder.phylo(tree, "postorder")
  n <- length(tree$tip.label)
  states <- c("A", "C", "G", "T")
  stopifnot(all(bases %in% states))
  tips <- lapply(tree$tip.label, function(label) {
    outer(states, bases[label, ], "==") * 1
  })
  initial <- matrix(1, nrow=4, ncol=ncol(bases))
  partial <- c(tips, rep(list(initial), tree$Nnode))
  for (i in seq_len(nrow(tree$edge))) {
    parent <- tree$edge[i, 1]
    child <- tree$edge[i, 2]
    days <- tree$edge.length[i]
    # Off-diagonal probability to a specified different base.
    # expm1(x) computes exp(x) - 1 accurately near zero.
    q <- -expm1(-clock * days) / 4
    transition <- diag(1 - 4*q, 4) + q
    incoming <- transition %*% partial[[child]]
    partial[[parent]] <- partial[[parent]] * incoming
  }
  # At the root the four bases have equal prior probability.
  sum(log(colMeans(partial[[n + 1]])) * sites$n)
}

score <- function(text, clock) {
  tree <- ape::read.tree(text=text)
  stopifnot(!anyDuplicated(tree$tip.label), setequal(tree$tip.label, rownames(dna)),
            all(tree$edge.length >= 0))
  direct <- direct_JC(tree, clock)
  # phangorn expects substitutions per site. Keep every zero.
  tree$edge.length <- tree$edge.length * (3 * clock / 4)
  fit <- pml(tree, data, model="JC")
  c(direct=direct, phangorn=as.numeric(logLik(fit)))
}

scores <- mapply(score, trees$tree, trees$clock, USE.NAMES=FALSE)
trees$Julia_difference <- trees$log_likelihood - scores["direct", ]
trees$phangorn_difference <- scores["phangorn", ] - scores["direct", ]
print(trees[c("chain","sweep","log_likelihood","Julia_difference","phangorn_difference")])
stopifnot(nrow(trees) > 0, max(abs(trees$Julia_difference)) < 1e-8,
          all(is.finite(trees$phangorn_difference)))
if (max(abs(trees$phangorn_difference)) >= 1e-8) {
  message("Inspect the phangorn differences. See the guide on zero-length branches.")
}
