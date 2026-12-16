# Where the sampling interface belongs

The initial experiment used Julia 1.13.5 and Pathogen at e88fda4. An
[AbstractMCMC](https://turinglang.org/docs/developers/inference/abstractmcmc-interface/)
5.18.0 step advanced a five-person SIR chain by calling `iterate!` once.
Starting from four independent copies of initialized state, `MCMCSerial`
and `SamplingOutput` returned a 30 × 4 matrix. Each entry preserved its chain
number, sweep number, warmup flag, number of changed infection times, one
parameter and a custom statistic. Keeping warmup gave 120 callbacks, including
the first five warmup sweeps per chain. Resuming a copy of chain one's saved
state returned sweep 31 without changing the earlier sample.

Supply a preinitialized `initial_state` to this interface. In this version a
fresh chain has a distinct initialization step before its warmup transitions.
The callback sees saved samples only. The driver numbers saves within the
current call and does not guarantee a copy of mutable sampler state.
Continuation needs the RNG as well as the state. The Pathogen adapter can
therefore share a sweep with the legacy driver while Pathogen retains control
of valid histories, parameter coordinates, proposal support and cached scores.

Three extracted series formed a 25 × 4 × 3 array after warmup. On this tiny
interface check, rank R-hat was 1.846 for the risk parameter and 1.217 for
mean finite infection time. Bulk ESS was 8.4 and 18.6 respectively. A discrete
change count had undefined tail ESS. These values test plumbing only. Make
numeric arrays concrete before calling
[MCMCDiagnosticTools](https://turinglang.org/MCMCDiagnosticTools.jl/stable/).
Version 0.3.20 adds that package and AbstractFFTs to this environment. The
array interface avoids an additional chain container and keeps parameters,
event summaries and user quantities on equal footing. A separate check using 60 retained
sweeps in each of four SIR chains compared all nine named quantities to
MCMCChains 8.1.0 with axes permuted to draw × quantity × chain. R-hat and
both ESS values matched exactly, including undefined tail ESS for a tied
parent indicator. The largest absolute MCSE difference was 5.6 × 10⁻¹⁷.
The automatic summary covered all nine quantities but lacked ESS per second
without timing metadata. Adding the container required 32 more external
packages in that environment. Current diagnostics and AbstractMCMC require Julia 1.10. Keep them optional so the Julia 1.1 core and
simulation workflow remain usable.

A [LogDensityProblems](https://github.com/tpapp/LogDensityProblems.jl) 2.2.1
target reproduced the marginal fixed-history risk score. One random-order
[stepping-out slice](https://github.com/TuringLang/SliceSampling.jl) sweep
(0.7.12) returned the score at its new parameters. A short
[AdvancedHMC](https://github.com/TuringLang/AdvancedHMC.jl) 0.8.8 NUTS
transition with numerical derivatives took seven leapfrog steps. This was an
interface check, not derivative validation. A direct ForwardDiff 1.5.1
gradient failed when reconstructing a risk vector of dual numbers. The
existing likelihood workspaces and many user risk functions also require
Float64. Keep a gradient-free path and validate a specialized smooth
conditional before using NUTS in comparisons.

A full DynamicPPL model would duplicate history construction and support
logic. [Turing's Gibbs rules](https://turinglang.org/Turing.jl/stable/api/Inference/)
also require components that change another variable's dimension or existence
to share that variable. Future moves that add episodes need a joint update.
Fixed-width conditional parameter blocks can be independent of that choice.
