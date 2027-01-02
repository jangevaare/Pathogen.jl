# A date and parent update for the fixed-introduction example in outbreaker2.
# Use one sequence per case, one generation per link, no contact data
# and equal collection delays of 1, 2 or 3 days.
day_weights <- function(param, data, pair) {
  local <- which(!is.na(param$alpha))
  stopifnot(data$N >= 2, length(unique(pair)) == 2L,
            all(data$has_dna), length(data$contacts) == 0,
            length(data$f_dens) == 3, all(data$f_dens == data$f_dens[1]),
            !identical(data$negative_si, FALSE), all(param$kappa[local] == 1),
            all((data$dates - param$t_inf) %in% 1:3),
            length(local) > 0L, param$mu > 0, param$mu < 1)

  # The other dates stay fixed. Each row is a possible calendar.
  choices <- matrix(param$t_inf, nrow=9, ncol=data$N, byrow=TRUE)
  choices[,pair[1]] <- data$dates[pair[1]] - rep(1:3, 3)
  choices[,pair[2]] <- data$dates[pair[2]] - rep(1:3, each=3)

  # Compare each local case to all possible parents. A tie or a later
  # parent has weight zero. A sequence difference contributes mu/(1-mu).
  # The common factor (1-mu)^L is the same for every possible parent.
  row <- rep(seq_len(9), times=length(local))
  child <- rep(local, each=9)
  lag <- choices[cbind(row,child)] - choices[row, , drop=FALSE]
  delay <- c(-Inf, data$log_w_dens[1, ])
  timing <- delay[1L + pmax(0L, lag)]
  timing[is.na(timing)] <- -Inf
  id <- data$id_in_dna
  distance <- data$D[id[child], id, drop=FALSE]
  loglink <- distance * qlogis(param$mu) + timing

  # Strictly earlier parents exclude cycles. For any given calendar
  # we can sum over every possible tree by multiplying the row totals.
  peak <- loglink[cbind(seq_along(row),max.col(loglink, ties.method="first"))]
  valid <- is.finite(peak)
  totals <- peak
  scaled <- loglink[valid, , drop=FALSE] - peak[valid]
  totals[valid] <- peak[valid] + log(rowSums(exp(scaled)))
  score <- rowSums(matrix(totals,nrow=9))
  stopifnot(any(is.finite(score)))
  list(choices=choices, loglink=loglink, row=row, score=score, local=local)
}

joint_days <- function(param, data) {
  # Choose two cases by sample day alone. Every case can be chosen first.
  i <- sample.int(data$N, 1)
  near <- setdiff(which(abs(data$dates - data$dates[i]) <= 2), i)
  if (length(near) == 0) near <- setdiff(seq_len(data$N), i)
  j <- near[sample.int(length(near), 1)]
  x <- day_weights(param, data, c(i,j))

  # For positive weights w, independent exponential clocks E/w with
  # mean 1/w ring first with probability proportional to w. Compare
  # log(w) - log(E) so even very small weights stay representable.
  k <- which.max(x$score - log(rexp(9)))
  param$t_inf <- as.integer(x$choices[k, ])
  # Restore all local parents before the next update reads the tree.
  links <- x$loglink[x$row == k, , drop=FALSE]
  param$alpha[x$local] <- max.col(links - log(rexp(length(links))),
                                 ties.method="first")
  param
}
