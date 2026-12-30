module Pathogen

  # Dependencies
  using SparseArrays,
        Distributed,
        DataFrames,
        Distributions,
        RecipesBase,
        Logging,
        StatsBase,
        Statistics,
        ProgressMeter,
        LinearAlgebra,
        PhyloModels,
        Random

  import Rmath

  import Distributions: loglikelihood

  # Methods for functions not in Base
  import StatsBase.mean,
         ProgressMeter.next!

  _default_rng() = Random.default_rng()

  # Core
  include("core/IndividualLevelModel.jl")
  include("core/Population.jl")
  include("core/rate_sums.jl")
  include("history/graph.jl")
  include("core/Events/Event.jl")
  include("history/history.jl")
  include("history/state.jl")
  include("core/Transmissions/Transmission.jl")
  include("history/state_edits.jl")
  include("core/Transmissions/AbstractTransmissionNetwork.jl")
  include("core/Transmissions/TransmissionNetwork.jl")

  # Simulation
  include("simulation/Simulation.jl")

  # Inference
  include("inference/TransmissionNetworkPrior.jl")
  include("history/genetic_partials.jl")
  include("inference/LikelihoodWorkspace.jl")
  include("likelihood/score.jl")
  include("inference/storage/draw.jl")
  include("inference/covariance.jl")
  include("inference/MarkovChain.jl")
  include("history/target.jl")
  include("history/rate_table.jl")
  include("history/rates.jl")
  include("history/constraints.jl")
  include("models/problem.jl")
  include("analysis/questions.jl")
  include("planning/plan.jl")
  include("inference/MCMC.jl")
  include("inference/network_logprobability.jl")
  include("inference/generate.jl")
  include("inference/SIRTimeGibbs.jl")
  include("inference/sir_reversals.jl")
  include("inference/loglikelihood.jl")
  include("inference/logprior.jl")
  include("inference/initialization/state.jl")
  include("inference/iterate!.jl")

  # Fixed-window histories and observation laws
  include("history/features.jl")
  include("history/formulas.jl")
  include("history/incremental.jl")
  include("history/observations.jl")
  include("history/sources.jl")
  include("history/replay.jl")
  include("history/preparation.jl")
  include("history/dense_rates.jl")
  include("history/interval_rates.jl")
  include("history/edits.jl")
  include("history/profile.jl")
  include("likelihood/changes.jl")
  include("history/simulation.jl")
  include("history/moves.jl")
  include("inference/transitions/sources.jl")
  include("history/inference.jl")
  include("history/rate_gibbs.jl")
  include("history/genetics.jl")
  include("likelihood/parent_sum.jl")
  include("history/source_blocks.jl")
  include("history/conditional.jl")
  include("history/conditional_status.jl")
  include("history/guided.jl")
  include("history/time_moves.jl")
  include("history/network_moves.jl")
  include("history/pair_times.jl")
  include("history/introductions.jl")
  include("history/clock_shift.jl")
  include("history/sir_times.jl")
  include("history/case_survival.jl")
  include("history/case_times.jl")
  include("history/case_status.jl")
  include("history/rate_allocation.jl")
  include("history/summary.jl")
  include("analysis/answers.jl")
  include("analysis/source_counts.jl")
  include("inference/schedule.jl")
  include("planning/rate_updates.jl")
  include("planning/schedules.jl")
  include("planning/pilot_error.jl")
  include("planning/comparison.jl")
  include("history/transmission_diagnostics.jl")
  include("history/transmission_tuning.jl")
  include("history/tempering.jl")
  include("history/particle_proposals.jl")
  include("history/annealing.jl")
  include("analysis/renewal_intervals.jl")
  include("history/reproduction.jl")
  include("analysis/question_results.jl")
  include("analysis/posterior.jl")
  include("analysis/realizations.jl")
  include("analysis/trajectories.jl")
  include("analysis/source_probabilities.jl")
  include("planning/capabilities.jl")
  include("planning/recommendations.jl")
  include("inference/algorithms/infer.jl")
  include("planning/pilot.jl")
  include("likelihood/fit.jl")
  include("simulation/predictive.jl")

  # Visualization
  include("visualization/styles.jl")
  include("visualization/history.jl")
  include("visualization/timeline.jl")
  include("visualization/trace.jl")

  export
    AbstractILM, ILM, TNILM, PhyloILM,
    DiseaseProcess, Acquisition, SI, SIR, SEI, SEIR, SIS, SIRS, SEIRS, generator,
    Event, History, transition,
    acquisitions, events_for, state_at, state_counts, retime,
    EpidemicModel, EpidemicState, LocalRate, SourceRates, FactorizedRates, RateFormula,
    prepare_rates, rate_gradient, RateGibbs, RateScale,
    EverInfected, InfectiousAt, EpisodeCount, InfectionDate, Before, InfectedBy,
    IntroductionCount, TransmissionRoute, ReproductionNumber, ParameterValue, ClockRate,
    recommend, infer, model_capabilities, outbreak_profile,
    PosteriorResult, posterior, posterior_predictive,
    realizations, RealizationSet, OutbreakRealization,
    state_probabilities, source_ranking, outbreak_distribution,
    saved_outbreak, selected_histories, epidemic_trajectory, outbreak_measures, transmission_probabilities,
    CustomQuestion, InferenceQuestion, Schedule, sampling_plan, question_draws, question_draws!, posterior_estimates,
    tune_sampler, tune_transmission,
    TemperedMCMC, tempering_diagnostics, tune_tempering, supports_tempering,
    ParticleFit, annealed_smc, particle_estimate,
    episode_incidence, estimate_Rt, cohort_reproduction,
    HistoryObservations, InferenceProblem, SamplingPlan, StartExhausted,
    GeneticTarget, target_draws, logtarget, logprior, loglikelihood,
    VisitSchedule, DelayedReports, Report, CallbackObservation, IndependentObservations,
    observation_loglikelihood, EventWindow, EventOccurrence, DurationConstraint, CaseReports, UnorderedCaseDates, AllCauses,
    SequenceSample, GeneticData, genealogy,
    EpisodeID, Transmission, source_probabilities, sample_sources,
    HistoryDraw, history_draws, conditional_status, move_diagnostics, transmission_diagnostics,
    apply_move, ResamplePath, UpdateParameters,
    ShiftEventTime, CaseTimeSweep, RateAllocation, SwapPaths, ResampleSources, WithSources,
    GuidedStart, ConditionalPath, EventTimeGibbs, LinkedShift, ReverseTransmission, SubtreeMove,
    PairTimeMove, JointIntroductions, ChangeSharedSource, ClockShift,
    Population,
    AbstractTransmissionNetwork,
    TransmissionNetwork,
    TransmissionNetworkPrior, link_frequencies,
    EndogenousTransmission, ExogenousTransmission,
    Simulation,
    simulate!,
    observe,
    MCMC, MarkovChain, start!, iterate!, SIRTimeGibbs,
    summary, innerjoin, leftantijoin
end
