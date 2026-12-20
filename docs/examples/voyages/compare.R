# Run from the repository root with source("docs/examples/voyages/compare.R").
# Source counts were developed by CDC. See NOTICE.txt for reuse terms.
voyages <- read.csv("docs/examples/voyages/counts.csv")

compare <- function(row, threshold = 3, odds_ratio = 1) {
  a <- row$passengers
  b <- row$crew
  m <- row$passenger_reports + row$crew_reports
  x <- max(0, m-b):min(m, a)
  logw <- dhyper(x, a, b, m, log = TRUE) + x * log(odds_ratio)
  w <- exp(logw - max(logw))
  higher <- x*b > (m-x)*a
  keep <- (100*x >= threshold*a) | (100*(m-x) >= threshold*b)
  stopifnot(any(keep))
  v <- exp(logw[keep] - max(logw[keep]))
  c(before = sum(w[higher]) / sum(w),
    after = sum(v[higher[keep]]) / sum(v),
    eligible = sum(w[keep]) / sum(w))
}

print(compare(voyages[10, ]))
