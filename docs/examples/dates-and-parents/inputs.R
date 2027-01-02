# Run from this example's directory with R >= 3.6 and outbreaker2 1.1.4.
# The original identifiers are in order of simulated infection. Give
# people new labels before building either fit. Apply the same ordering
# to the sample dates and all rows of the sequence alignment.
library(ape)
data("fake_outbreak", package="outbreaker2")
x <- fake_outbreak
ids <- seq_along(x$sample)
set.seed(805828, sample.kind="Rejection")
perm <- sample.int(length(ids))
dna <- x$dna[perm, , drop=FALSE]
rownames(dna) <- as.character(ids)
observed_days <- as.integer(x$sample[perm])

# These withheld values are used only in export and evaluation.
answers <- function() {
  parent <- match(x$ances[perm], perm)
  stopifnot(identical(is.na(parent), unname(is.na(x$ances[perm]))))
  stopifnot(all(perm[parent] == x$ances[perm], na.rm=TRUE))
  data.frame(id=ids, parent=parent, first_day=as.integer(x$onset[perm]))
}
