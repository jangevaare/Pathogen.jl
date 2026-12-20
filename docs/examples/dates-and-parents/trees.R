# Run in this directory after saving the Julia trees in output/trees.csv.
library(phangorn)
sites <- read.csv("patterns.csv", stringsAsFactors=FALSE)
trees <- read.csv("output/trees.csv", stringsAsFactors=FALSE)
bases <- do.call(cbind, strsplit(sites$pattern, "", fixed=TRUE))
rownames(bases) <- paste0("s", seq_len(nrow(bases)))
dna <- bases[, rep(seq_len(ncol(bases)), times=sites$n)]
stopifnot(all(dim(dna) == c(30, 10000)))
data <- phyDat(dna, type="DNA")

score <- function(text, clock) {
  tree <- ape::read.tree(text=text)
  stopifnot(!anyDuplicated(tree$tip.label), setequal(tree$tip.label, rownames(dna)))
  # Convert days to expected substitutions per site. Keep every zero.
  tree$edge.length <- tree$edge.length * (3 * clock / 4)
  as.numeric(logLik(pml(tree, data, model="JC")))
}
trees$phangorn <- mapply(score, trees$tree, trees$clock, USE.NAMES=FALSE)
trees$difference <- trees$phangorn - trees$log_likelihood
print(trees[c("chain","sweep","log_likelihood","phangorn","difference")])
stopifnot(nrow(trees) > 0, max(abs(trees$difference)) < 1e-8)
