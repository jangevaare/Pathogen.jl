# Run with EpiEstim 2.2-5. The first lag is day zero in this interface.
incidence <- data.frame(
  local=c(0L,18L,25L,22L,21L,15L,12L,9L,7L,5L),
  imported=c(10L,1L,2L,0L,1L,0L,0L,0L,0L,0L)
)
config <- EpiEstim::make_config(list(
  si_distr=c(0,0.6,0.3,0.1), t_start=4:8, t_end=6:10,
  mean_prior=2, std_prior=1
))
fit <- EpiEstim::estimate_R(incidence, method="non_parametric_si", config=config)
print(fit$R, digits=12)
