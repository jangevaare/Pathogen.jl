# Run next to daily.csv with EpiEstim 2.2-5.
nsw <- read.csv("daily.csv", stringsAsFactors=FALSE)
local <- nsw$local_cases
imported <- nsw$overseas + nsw$interstate
stopifnot(nrow(nsw) == 53, sum(local) == 1183, sum(imported) == 1794)
config <- EpiEstim::make_config(list(
  si_distr=c(0,1,2,3,4,5,4,3,2,1)/25,
  t_start=10:47, t_end=16:53, mean_prior=2, std_prior=1
))
calculate <- function(local, imported) {
  incidence <- data.frame(local=local, imported=imported)
  # Before the first possible window, the series needs a seed.
  # Both classes contribute the same pressure to all later days.
  incidence$imported[1] <- sum(incidence[1, ])
  incidence$local[1] <- 0L
  fit <- EpiEstim::estimate_R(incidence, method="non_parametric_si", config=config)
  cbind(date=nsw$date[fit$R$t_end], fit$R)
}
separate <- calculate(local, imported)
combined <- calculate(local + imported, 0L)
excluded <- calculate(local, 0L)
for (result in list(separate, combined, excluded)) {
  print(result[result$date == "2020-03-25", ], digits=10)
}
