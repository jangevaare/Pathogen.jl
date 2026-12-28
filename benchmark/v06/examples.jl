# All three studies ask whether one particular person infected a second
# person. Each uses a retained transmission network so we can compare a
# sampled source with its conditional probability on exactly the same draws.
function recurrent_study()
  people = Population(DataFrame(name=["A", "B"]))
  horizon = log(4.0)
  disease = SIS(SourceRates(0.5, [0.0 1.0; 1.0 0.0]), 0.5)
  visits = VisitSchedule([(1,horizon/3), (1,2horizon/3), (1,horizon)];
                         sensitivity=0.8, specificity=0.9, missed=[false,true,false])
  model = TNILM(people, disease; initial=[:S,:S], window=(0.0,horizon), observations=visits)
  records = HistoryObservations(model, [false,missing,false])
  known = Dict(2 => [Event(2, :S => :I, 0.6762752085397787)])
  return InferenceProblem(records; fixed_paths=known), (2,1), :conditional
end

function one_pass_study()
  # The first 24 of 40 residents have reported infections and removals.
  # Every reported date has a range of possible event dates. The other
  # 16 residents are known to have remained susceptible throughout.
  people = Population(DataFrame(id=1:40))
  disease = SIR(SourceRates(0.035, fill(0.025,40,40)), 0.18)
  model = TNILM(people, disease; initial=fill(:S,40), window=(0.0,24.0))
  dates = collect(range(3.0,15.0;length=24))
  reports = CaseReports([dates; fill(nothing,16)]; delay=(0,2),
                       removals=[dates .+ 6; fill(nothing,16)], removal_delay=(0,1))
  return InferenceProblem(model; constraints=reports), (12,4), :sir
end

function genetic_study()
  people = Population(DataFrame(id=1:2))
  disease = SI(SourceRates(0.5, ones(2,2)))
  samples = [SequenceSample(1,1,2.0,Pathogen.DNASeq("A")),
             SequenceSample(2,2,3.0,Pathogen.DNASeq("C"))]
  genetics = GeneticData(Pathogen.JC69(0.25), samples)
  model = PhyloILM(people, disease; initial=[:I,:S], window=(0.0,4.0), genetics)
  paths = Dict(1 => Event[], 2 => [Event(2, :S => :I, 1.5)])
  return InferenceProblem(model; fixed_paths=paths), (2,1), :fixed
end
