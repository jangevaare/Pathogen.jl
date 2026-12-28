# Start a fresh Julia process for this script. Keep the package caches in
# place so dependency installation is separate from first use.
load_time = @elapsed using Pathogen
using Random, DataFrames, Printf, LinearAlgebra, Statistics
include("examples.jl")

const chains = 2
const pilot = (refine=2, warmup=8, sweeps=32, batches=4)
const warmup = 32
const sweeps = 256
const repetitions = 3

# Use Julia's compiler clock, as in @time. The first invocation of a new
# family can reuse code compiled for earlier families in this process.
function first_use(action)
  Base.cumulative_compile_timing(true)
  before = first(Base.cumulative_compile_time_ns())
  try
    measurement = @timed action()
    spent = first(Base.cumulative_compile_time_ns()) - before
    return (; value=measurement.value, elapsed=measurement.time, compilation=spent/1e9)
  finally
    Base.cumulative_compile_timing(false)
  end
end

function prepare(problem, recipient, source, strategy)
  question = InfectedBy(recipient, source)
  return recommend(MersenneTwister(52), problem, question; chains, strategy, pilot)
end

function production(problem, plan)
  # Start independent production streams, complete warmup and take a
  # single sweep. That sweep is omitted from each measured answer below.
  return infer(MersenneTwister(53), problem, plan; warmup, sweeps=1)
end

function precision_report(fit, question, sampling_time)
  # Keep the very first production row out of these summaries. burnin=2
  # removes both that row and the stored initial state from each chain.
  evaluate() = only(eachrow(posterior_estimates(fit, question; burnin=2)))
  row = evaluate()
  @assert row.draws == chains*sweeps
  reports = [@timed evaluate() for _ in 1:repetitions]
  elapsed = median(record.time for record in reports)
  total = sampling_time + elapsed
  precision = ismissing(row.mcse) || row.mcse == 0 ? missing : inv(row.mcse^2*total)
  number(x) = ismissing(x) ? "—" : @sprintf("%.6g",x)
  @printf("| %s | %.7f | %s | %s | %s | %.3f | %s |\n", row.estimator, row.estimate,
          number(row.mcse), number(row.rhat), number(row.effective_samples),
          1e6*elapsed/row.draws, number(precision))
  return row
end

function compare(name, study)
  println("\n## ", name, "\n")
  flush(stdout)
  built = first_use(study)
  problem, (recipient,source), strategy = built.value
  planned = first_use(() -> prepare(problem, recipient, source, strategy))
  started = first_use(() -> production(problem, planned.value))
  @printf("First construction took %.3f s, first planning %.3f s and first production setup %.3f s. ",
          built.elapsed, planned.elapsed, started.elapsed)
  @printf("Julia recorded %.3f s of compilation during these calls.\n\n",
          built.compilation + planned.compilation + started.compilation)
  flush(stdout)

  # The second plan uses the same random seed and evidence. Its timers
  # exclude the first compilation of model-specific methods.
  measured = @timed prepare(problem, recipient, source, strategy)
  plan = measured.value
  report = plan.assessment
  @assert length(plan.starts) == chains
  @assert all(state -> isfinite(logtarget(problem,state)), plan.starts)
  @printf("The repeated pilot took %.4f s. Start search and setup took %.4f s. ",
          measured.time, report.starts.seconds)
  println("Attempts per chain to find the first valid state were ",
          join(report.starts.attempts, " and "), ".")
  alternatives = sum(report.starts.alternatives)
  retained = count(report.starts.replaced)
  if alternatives > 0
    label = alternatives == 1 ? "alternative" : "alternatives"
    println("The planner considered $alternatives $label and used $retained.")
  end
  println("The planner reported `", report.status, "` after ", report.rounds, " rounds. ",
          "It retained `", plan.strategy, "` with the `", only(plan.estimators), "` estimator.\n")
  timing = only(eachrow(report.sampler.timing))
  @printf("Setup and warmup took %.5f s, followed by %.5f s preparing the measured sweeps.\n\n",
          timing.warmup_and_setup, timing.preparation)
  println("| Pilot estimator | Estimate | Monte Carlo error | Seconds | Trace |")
  println("|---|---:|---:|---:|---|")
  for row in eachrow(report.sampler.comparisons)
    println("| ", row.estimator," | ",round(row.estimate;digits=7)," | ",
            ismissing(row.mcse) ? "—" : round(row.mcse;sigdigits=5)," | ",
            round(row.seconds;digits=6)," | ",row.trace," |")
  end

  baseline = production(problem, plan)
  iterate!(deepcopy(baseline), 1, plan)
  # Every measured repeat starts with identical chain states and RNGs.
  # Save all draws, as in a fit used for later scientific questions.
  measurements = map(1:repetitions) do _
    fit = deepcopy(baseline)
    GC.gc()
    @timed iterate!(fit, sweeps, fit.plan)
  end
  fit = first(measurements).value
  elapsed = median(sample.time for sample in measurements)
  allocated = median(sample.bytes for sample in measurements)
  stored = mean(Base.summarysize((chain.draws[3:end],chain.saved_sweeps[3:end]))
                for chain in fit.markov_chains)
  memory = mean(Base.summarysize,fit.markov_chains)
  @printf("\nThe median time for %d chain sweeps was %.4f s. ", chains*sweeps, elapsed)
  @printf("One chain sweep took %.1f μs and allocated %.0f bytes. ",
          1e6*elapsed/(chains*sweeps), allocated/(chains*sweeps))
  @printf("Each chain occupied %.0f bytes on average, including %.0f bytes for its retained draws.\n\n",
          memory, stored)
  println("| Estimator | Probability | Monte Carlo error | Split R-hat | Effective draws | μs per answer | Precision per second |")
  println("|---|---:|---:|---:|---:|---:|---:|")
  for method in (:draw, :conditional)
    question = InfectedBy(recipient,source;estimator=method)
    result = precision_report(fit,question,elapsed)
    if study === genetic_study && method === :conditional
      mismatch = -expm1(-0.5)
      @assert result.estimate ≈ 2 * mismatch / (1 + 2 * mismatch)
    end
  end
  flush(stdout)
end

println("# Measured work in the three examples\n")
println("Julia ", VERSION, " on ", Sys.KERNEL, ", ", Sys.ARCH, ", ", Sys.CPU_NAME,
        ". Julia threads ", Threads.nthreads(), ". BLAS threads ", BLAS.get_num_threads(),
        ". Optimization level ", Base.JLOptions().opt_level, ".")
@printf("Loading Pathogen in a fresh process took %.3f s.\n",load_time)
compare("Recurrent infections in two people", recurrent_study)
compare("One infection at most in each of 40 residents", one_pass_study)
compare("A source question with two sequences", genetic_study)

# B's first acquisition is recorded, and the complete path rules out
# another acquisition. No sweep can answer a question about its source.
problem, _, strategy = recurrent_study()
absent = InfectedBy(2,1; episode=2)
unresolved = recommend(MersenneTwister(52), problem, absent; chains, strategy, pilot)
@assert unresolved.assessment.status === :inconclusive
println("\n## A pilot with no answer\n")
println("B had no second episode in any of the ",
        unresolved.assessment.rounds, " comparison rounds. The pilot was ",
        unresolved.assessment.status, " and retained the original `", unresolved.strategy,
        "` schedule. It did not infer zero probability for any source.")
