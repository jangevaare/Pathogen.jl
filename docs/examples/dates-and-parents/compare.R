# Run with outbreaker2 1.1.4. The dates are sample days.
library(outbreaker2)
source("inputs.R")
source("joint.R")

# Check that both analyses see the same collection dates and columns.
# The Julia file stores repeated alignment columns as pattern counts.
dates <- read.csv("sample.csv")
sites <- read.csv("patterns.csv", stringsAsFactors=FALSE)
patterns <- table(apply(toupper(as.character(dna)), 2, paste0, collapse=""))
stopifnot(identical(dates$id, ids), identical(dates$sample, observed_days),
          !anyDuplicated(sites$pattern), setequal(names(patterns), sites$pattern),
          identical(as.integer(patterns[sites$pattern]), sites$n))

inputs <- outbreaker_data(dna=dna, dates=observed_days,
                          w_dens=x$w, f_dens=rep(1/3,3))
stopifnot(all(inputs$dates == observed_days))

# Screen once, so all four comparison chains condition on the same
# introductions. Keep one generation per internal link.
screen_imports <- function(steps=5000L, seed=40401L, threshold=5) {
  set.seed(seed)
  cfg <- create_config(n_iter=1200L, n_iter_import=steps, sample_every_import=20L,
                       init_tree="star", outlier_threshold=threshold,
                       move_kappa=FALSE, move_swap_cases=FALSE,
                       prior_mu=10)
  # Use this screen only to define a fixed set for the exercise.
  check <- as.data.frame(outbreaker(data=inputs, config=cfg))
  labels <- paste0("alpha_", seq_len(inputs$N))
  stopifnot(all(labels %in% names(check)))
  is.na(unlist(check[1, labels], use.names=FALSE))
}

fit_chain <- function(c, imports, burn=3000L, n=15000L, every=10L,
                      moves=custom_moves(t_inf=joint_days), seed=40401L) {
  # The chain number selects one of four starting configurations.
  # Change seed to repeat the comparison from a fresh random stream.
  stopifnot(length(c) == 1L, c %in% 1:4)
  set.seed(seed+c)
  day <- inputs$dates
  # Start with different trees, using strictly earlier samples.
  alpha <- vapply(seq_along(day), function(i) {
    if (imports[i]) return(NA_integer_)
    earlier <- which(day < day[i] & inputs$w_dens[pmax(1, day[i]-day)] > 0)
    stopifnot(length(earlier) > 0L)
    earlier[sample.int(length(earlier), 1L)]
  }, 1L)
  # A swap could exchange the role of an introduction and its child.
  # Preserve the screened introductions in every comparison chain.
  cfg <- create_config(init_tree=alpha, find_import=FALSE, move_swap_cases=FALSE,
                       init_mu=c(0.00001,0.00005,0.0001,0.0005)[c],
                       init_t_inf=day-c(1L,2L,3L,2L)[c],
                       move_kappa=FALSE, prior_mu=10,
                       n_iter=n, sample_every=every)
  chain <- as.data.frame(outbreaker(data=inputs, config=cfg, moves=moves))
  stopifnot(all(is.finite(chain$post)), all(is.finite(chain$mu)))
  chain <- chain[chain$step > burn, ]
  stopifnot(nrow(chain) > 0L, !anyDuplicated(chain$step))
  do.call(rbind, lapply(seq_along(day), function(i) {
    a <- chain[[paste0("alpha_", i)]]
    infection <- chain[[paste0("t_inf_", i)]]
    k <- chain[[paste0("kappa_", i)]]
    stopifnot(length(a) == nrow(chain), length(infection) == nrow(chain),
              length(k) == nrow(chain), all(is.na(a) == imports[i]),
              all((day[i]-infection) %in% 1:3))
    if (!imports[i]) {
      stopifnot(all(k == 1L), all(a %in% seq_along(day)), all(a != i))
    }
    data.frame(chain=c, sweep=chain$step, id=i,
               day=infection,
               parent=ifelse(is.na(a), 0L, a), mu=chain$mu, score=chain$post)
  }))
}

compare <- function(imports=screen_imports(), ...) {
  message("Screened introductions ", paste(which(imports), collapse=", "))
  results <- lapply(1:4, fit_chain, imports=imports, ...)
  draws <- do.call(rbind, results)
  stopifnot(!anyDuplicated(draws[c("chain","sweep","id")]))
  # The simulation truth enters only now.
  validation <- answers()
  stopifnot(isTRUE(all.equal(read.csv("validation.csv"), validation, check.attributes=FALSE)))
  scores <- do.call(rbind, lapply(seq_len(nrow(validation)), function(i) {
    subset <- draws[draws$id == i, ]
    p <- validation$parent[i]
    data.frame(id=i, introduction=is.na(p),
               support=mean(subset$parent == ifelse(is.na(p), 0L, p)),
               day_support=mean(subset$day == validation$first_day[i]),
               error_days=abs(mean(subset$day)-validation$first_day[i]))
  }))
  print(aggregate(cbind(support, day_support, error_days) ~ introduction, scores, mean))
  invisible(draws)
}
