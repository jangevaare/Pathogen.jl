module QuestionExamples

using DataFrames, Distributions, Pathogen, PhyloModels, Random

"""
Three deliberately chosen histories with equal weight. The first has the
route A₁ → B₁ → A₂. The second ends after A recovers. In the third, A's
second episode comes from outside. These teaching examples are selected
starts at sweep zero. Use them to check the arithmetic of the summaries.
"""
function competing_histories()
  rng = MersenneTwister(510)
  roster = Population(DataFrame(name=["A","B"], x=[0.,1.], y=[0.,1.]))
  rates = SourceRates(RateFormula(:outside), [0. 1.; 1. 0.])
  samples = [SequenceSample(1,1,1.5,DNASeq("AC")), SequenceSample(2,2,3.5,DNASeq("AT"))]
  genetics = GeneticData(p -> JC69(p.clock),samples)
  visits = VisitSchedule([(1,5.)]; sensitivity=0.8, specificity=0.9)
  model = PhyloILM(roster,SIS(rates,1.); initial=[:S,:S], window=(0.,6.),
                   observations=visits, genetics)
  fit = MCMC(model; data=[false], parameters=(outside=1.,clock=0.3),
             priors=(outside=Gamma(2.,0.5),clock=Gamma(2.,0.15)), substitution_parameters=(:clock,))
  for (index,date) in enumerate((4.,nothing,4.5))
    events = [Event(11,1,:S=>:I,1.), Event(21,2,:S=>:I,2.), Event(12,1,:I=>:S,3.)]
    links = [Transmission(EpisodeID(1,11),nothing),
             Transmission(EpisodeID(2,21),EpisodeID(1,11))]
    if !isnothing(date)
      push!(events,Event(13,1,:S=>:I,date))
      source = index == 1 ? EpisodeID(2,21) : nothing
      push!(links,Transmission(EpisodeID(1,13),source))
    end
    parameters = (outside=index/2,clock=(index+1)/10)
    start!(rng,fit; history=History(model,events),sources=links,parameters)
  end
  return fit
end

"""Two acquisitions, each equally likely to arise from outside or one eligible source."""
function two_introductions()
  roster = Population(DataFrame(name=["A","B","C"], x=[0.,1.,2.], y=[0.,1.,0.]))
  rates = SourceRates(1.,[0. 1. 0.; 0. 0. 1.; 0. 0. 0.])
  model = ILM(roster,SI(rates); initial=[:I,:S,:S], window=(0.,3.))
  history = History(model,[Event(2,:S=>:I,1.),Event(3,:S=>:I,2.)])
  return start!(MersenneTwister(511),MCMC(model); history)
end

"""
    second_episode(; sweeps=100)

A's two illnesses and the recovery between them are known. B is infectious
throughout. Each acquisition has outside rate 3 and rate 2 from B. The
source is unobserved, so the exact probability for B is 2 / (3 + 2).
"""
function second_episode(; sweeps=100)
  people = Population(DataFrame(name=["A", "B"]))
  rates = SourceRates(3.0, [0.0 0.0; 2.0 0.0])
  model = TNILM(people, SIS(rates, 1.0); initial=[:S, :I], window=(0.0, 4.0))
  fixed_paths = Dict(1 => [Event(1, :S => :I, 1.0), Event(1, :I => :S, 2.0),
                           Event(1, :S => :I, 3.0)], 2 => Event[])
  problem = InferenceProblem(model; fixed_paths)
  question = InfectedBy(1, 2; episode=2)
  plan = recommend(MersenneTwister(900), problem, question; chains=2,
                   pilot=(refine=1, warmup=4, sweeps=8, batches=2))
  display(plan)
  fit = infer(MersenneTwister(901), problem, plan; warmup=5, sweeps)
  return posterior(fit, question)
end

"""Each row specifies the expected answer and probability that the answer is defined."""
function questions()
  count_events = CustomQuestion("Recorded changes of state", draw -> length(draw.state.history);
                                outcome=:count, units="changes", always_defined=true)
  return (
    (EverInfected(1), 1., 1.),
    (InfectiousAt(1,5.), 2/3, 1.),
    (EpisodeCount(1), 5/3, 1.),
    (InfectionDate(1;episode=2), 4.25, 2/3),
    (Before(2,1;other_episode=2), 1., 2/3),
    (InfectedBy(1,2;episode=2,estimator=:draw), 0.5, 2/3),
    (IntroductionCount(), 4/3, 1.),
    (TransmissionRoute(1,2,(1,2)), 0.5, 2/3),
    (ReproductionNumber(from=0.,to=2.), 2/3, 1.),
    (ParameterValue(:outside), 1., 1.),
    (ClockRate(), 0.3, 1.),
    (count_events, 11/3, 1.))
end

end
