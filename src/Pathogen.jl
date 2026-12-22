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

  # Distributions.probs is part of the public API. OnlineStats also exports probs.
  using OnlineStats: OnlineStats, value

  # Methods for functions not in Base
  import StatsBase.mean,
         StatsBase.mode,
         ProgressMeter.next!

  # Use the runtime default RNG, retaining compatibility with older Julia.
  @static if isdefined(Random, :default_rng)
    _default_rng() = Random.default_rng()
  else
    _default_rng() = Random.GLOBAL_RNG
  end

  # Core
  include("core/IndividualLevelModel.jl")
  include("core/DiseaseStateSequence.jl")
  include("core/DiseaseState.jl")
  include("core/Population.jl")
  include("core/rate_sums.jl")
  include("history/graph.jl")
  include("core/Events/Event.jl")
  include("history/history.jl")
  include("core/Events/Events.jl")
  include("history/courses.jl")
  include("histories/state.jl")
  include("core/Events/EventRates.jl")
  include("core/Events/EventObservations.jl")
  include("core/Risks/AbstractRisk.jl")
  include("core/Risks/RiskFunctions.jl")
  include("core/Risks/RiskParameters.jl")
  include("core/Transmissions/Transmission.jl")
  include("histories/edits.jl")
  include("core/Transmissions/AbstractTransmissionNetwork.jl")
  include("core/Transmissions/TransmissionNetwork.jl")
  include("core/Transmissions/TransmissionRates.jl")
  include("core/Transmissions/TransmissionRateCache.jl")
  include("core/initialize.jl")
  include("core/update!.jl")

  # Simulation
  include("simulation/Simulation.jl")
  include("simulation/generate/Event.jl")
  include("simulation/generate/Tree.jl")
  include("simulation/generate/EventObservations.jl")
  include("simulation/generate/Transmission.jl")
  include("simulation/update!.jl")
  include("simulation/simulate!.jl")

  # Inference
  include("inference/TransmissionNetworkDistribution.jl")
  include("inference/RiskPriors.jl")
  include("inference/EventExtents.jl")
  include("history/genetic_partials.jl")
  include("inference/LikelihoodWorkspace.jl")
  include("likelihood/score.jl")
  include("inference/storage/draw.jl")
  include("inference/MarkovChain.jl")
  include("history/target.jl")
  include("history/rates.jl")
  include("history/constraints.jl")
  include("models/problem.jl")
  include("analysis/questions.jl")
  include("planning/plan.jl")
  include("inference/MCMC.jl")
  include("inference/_bounds.jl")
  include("inference/network_logprobability.jl")
  include("inference/generate.jl")
  include("inference/initialize.jl")
  include("inference/SIRTimeGibbs.jl")
  include("inference/sir_reversals.jl")
  include("inference/update!.jl")
  include("inference/loglikelihood.jl")
  include("inference/logprior.jl")
  include("inference/start!.jl")
  include("inference/initialization/state.jl")
  include("inference/iterate!.jl")
  include("inference/summary.jl")

  # Fixed-window histories and observation laws
  include("history/features.jl")
  include("history/formulas.jl")
  include("history/incremental.jl")
  include("history/observations.jl")
  include("history/sources.jl")
  include("history/replay.jl")
  include("history/preparation.jl")
  include("history/dense_rates.jl")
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
  include("history/summary.jl")
  include("analysis/answers.jl")
  include("inference/schedule.jl")
  include("history/planning.jl")
  include("history/tuning.jl")
  include("history/transmission_diagnostics.jl")
  include("history/transmission_tuning.jl")
  include("history/tempering.jl")
  include("history/particle_proposals.jl")
  include("history/annealing.jl")
  include("history/reproduction.jl")
  include("analysis/question_results.jl")
  include("planning/capabilities.jl")
  include("planning/recommendations.jl")
  include("inference/algorithms/infer.jl")
  include("likelihood/reports.jl")
  include("likelihood/fit.jl")
  include("simulation/predictive.jl")
  include("inference/replay.jl")

  # Visualization
  include("visualization/styles.jl")
  include("visualization/epidemic_curve.jl")
  include("visualization/history.jl")
  include("visualization/timeline.jl")
  include("visualization/epidemic_curve_distribution.jl")
  include("visualization/observations.jl")
  include("visualization/population.jl")
  include("visualization/transmission_network.jl")
  include("visualization/transmission_network_distribution.jl")
  include("visualization/degree_distribution.jl")
  include("visualization/trace.jl")

  # re-export PhyloModels, DataFrames, Distributions
  for pkg in [PhyloModels, DataFrames, Distributions]
    for name in names(pkg)
      @eval export $(name)
    end
  end

  export
    AbstractILM, ILM, TNILM, PhyloILM, TransmissionNetworkILM, PhylodynamicILM,
    SEIR, SEI, SIR, SI, DiseaseStateSequence,
    DiseaseState, DiseaseStates,
    DiseaseGraph, Transition, Event, History, transition,
    acquisitions, events_for, state_at, state_counts, retime,
    State_S, State_E, State_I, State_R,
    EpidemicModel, EpidemicState, LocalRate, SourceRates, FactorizedRates, RateFormula,
    prepare_rates, rate_gradient, RateGibbs, RateScale,
    EverInfected, InfectiousAt, EpisodeCount, InfectionDate, Before, InfectedBy,
    IntroductionCount, TransmissionRoute, ReproductionNumber, ParameterValue, ClockRate,
    recommend, infer, model_capabilities, outbreak_profile,
    InferenceQuestion, Schedule, sampling_plan, question_draws, question_draws!, posterior_estimates,
    tune_sampler, tune_transmission,
    TemperedMCMC, tempering_diagnostics, tune_tempering, supports_tempering,
    ParticleFit, annealed_smc, particle_estimate,
    episode_incidence, estimate_Rt, cohort_reproduction,
    LikelihoodWorkspace, HistoryScore, HistoryObservations, replay, GeneticTarget, logtarget,
    VisitSchedule, DelayedReports, Report, CallbackObservation, IndependentObservations,
    observation_loglikelihood, EventWindow,
    SequenceSample, GeneticData, genealogy,
    EpisodeID, Transmission, source_probabilities, sample_sources,
    HistoryDraw, history_draws, conditional_status, move_diagnostics, transmission_diagnostics,
    apply_move, ResamplePath, UpdateParameters,
    ShiftEventTime, SwapPaths, ResampleSources, WithSources,
    GuidedStart, ConditionalPath, EventTimeGibbs, LinkedShift, ReverseTransmission, SubtreeMove,
    PairTimeMove, JointIntroductions, ChangeSharedSource, ClockShift,
    RiskFunctions, RiskParameters, RiskPriors,
    Population,
    AbstractTransmissionNetwork,
    TransmissionNetwork,
    TransmissionNetworkDistribution, TNDistribution,
    TransmissionNetworkPrior, TNPrior,
    TransmissionNetworkPosterior, TNPosterior,
    EndogenousTransmission, ExogenousTransmission,
    Simulation,
    next!, simulate!, generate,
    Events, EventObservations, EventExtents,
    observe,
    MCMC, MarkovChain, start!, iterate!, SIRTimeGibbs,
    summary, mean, mode, innerjoin, leftantijoin
end
