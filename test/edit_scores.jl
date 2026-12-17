@testset "Retiming a jump includes bystander survival and the final window" begin
  # A is initially the only possible source for B. C stays susceptible.
  # Infection of B removes a rate of 0.7 but adds recovery at 0.5
  # and an extra rate of 3 for C. The total rises by 2.8.
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:3))
  pair = sparse([0.0 0.7 0.2; 0.0 0.0 3.0; 0.0 0.0 0.0])
  m = EpidemicModel(TNILM, g, pop, [:I,:S,:S], (0, 4),
                    (acquire=SourceRates(0.0, pair), recover=0.5))
  fit = MCMC(m)
  h = History(g, m.initial, m.window, [Event(1,2,:acquire,1.2)])
  start!(MersenneTwister(63), fit; history=h)
  draw = first(fit.markov_chains).current
  work = LikelihoodWorkspace(m)
  next = Pathogen._rescore(work, fit.problem, draw, retime(h, 1, 1.3))
  @test next.score.epidemic - draw.score.epidemic ≈ 2.8 * 0.1
  @test next.score ≈ replay(fit, next)
  @test work.updates.edits == 1
  # Removing the only contributor is unsupported, and leaves both the
  # current state and subsequent likelihood differences intact.
  invalid = History(g, m.initial, m.window, [h.events; Event(2,1,:recover,0.8)])
  @test Pathogen._rescore(work, fit.problem, draw, invalid) === nothing
  @test draw.history.events == h.events && draw.score == replay(fit, draw)
  again = Pathogen._rescore(work, fit.problem, next, h)
  @test again.score ≈ draw.score
  @test again.sources == draw.sources
end

@testset "Edits across changes, jumps, visits, suppressions and entry" begin
  g = DiseaseGraph(:SIS)
  pop = Population(DataFrame(id=1:4))
  rates = SourceRates(0.1, LocalRate((p,pop,i,j,s,k) -> k*i/(j+1)))
  m = EpidemicModel(ILM, g, pop, [:S,:I,:S,:S], (0,4), (acquire=rates,recover=0.5);
                    changes=[0.5,1.8,3.1])
  h = History(g, m.initial, m.window, [Event(5,1,:acquire,0.4), Event(7,2,:recover,0.9),
              Event(2,3,:acquire,1.1), Event(9,1,:recover,2.0), Event(1,1,:acquire,3.0)])
  @test [e.id for e in events_for(h,1)] == [5,9,1]
  @test isempty(collect(events_for(h,4)))
  visits = VisitSchedule([(1,0.5),(1,2.3),(3,1.1),(4,4.0)]; sensitivity=0.8, specificity=0.9)
  reports = DelayedReports([:acquire], Dict(1=>[(0,2.1),(3,4)], 3=>[(0,4)]);
                           delay=Exponential(0.4), detection=0.75, recurrent=true,
                           suppress_on=[:recover])
  law = IndependentObservations(visits, reports)
  fit = MCMC(m, law, ([true,false,true,false], [Report(1,3.6)]))
  start!(MersenneTwister(5), fit; history=h)
  draw = first(fit.markov_chains).current
  work = LikelihoodWorkspace(m)
  edited = [retime(h, 5, 0.5), retime(h, 5, 1.3), retime(h, 7, 0.1), retime(h, 9, 2.6),
            retime(h, 1, 3.1), retime(retime(h, 5, 1.2), 1, 3.3),
            History(g, m.initial, m.window, [h.events[2:3]; Event(8,1,:acquire,2.4)]),
            History(g, m.initial, m.window, [h.events; Event(3,3,:recover,4.0)])]
  for proposal in edited
    next = Pathogen._rescore(work, fit.problem, draw, proposal)
    @test next.score ≈ replay(fit, next)
    @test Pathogen._rescore(work, fit.problem, next, h).score ≈ draw.score
  end
  @test work.updates.edits == 2 * length(edited)
  @test Pathogen._rescore(work, fit.problem, draw, retime(h, 1, 3.8)) === nothing
  @test draw.score == replay(fit, draw)
  # A missing report for another individual can depend on this person's
  # history. A general observation callback requires full rescoring.
  detection(u, onset, p) = state_at(u,1,onset.time) == :I ? 0.1 : 0.7
  law = DelayedReports([:acquire], Dict(3=>[(0,4)]); delay=Exponential(), detection=detection)
  fit = MCMC(m, law, Report[])
  start!(MersenneTwister(6), fit; history=h)
  state = first(fit.markov_chains).current
  next = Pathogen._rescore(work, fit.problem, state, retime(h,5,1.3))
  @test next.score.observation != state.score.observation
  @test next.score ≈ replay(fit, next)
end
