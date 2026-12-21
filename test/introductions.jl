struct IntroductionTestRNG <: AbstractRNG
  rank::Int
  source::Union{Nothing,EpisodeID}
  uniform::Float64
end
Random.rand(rng::IntroductionTestRNG) = rng.uniform
Random.rand(rng::IntroductionTestRNG, ranks::UnitRange{Int}) = ranks[rng.rank]
Random.rand(rng::IntroductionTestRNG, parents::Vector{EpisodeID}) =
  parents[findfirst(==(rng.source), parents)]

@testset "Joint introductions preserve the genetic target" begin
  dates = [1.5, 3.5, 0.5, 2.5]
  order = [2, 1, 4, 3]
  episode(i) = EpisodeID(i, 100 + 3i)
  samples = [SequenceSample(10+i, i, 5+i/10, DNASeq(s)) for
             (i, s) in enumerate(["CTT", "ATC", "ATT", "CGA"])]
  weights = [0.05 + 0.1*mod(4i+j, 7) for i in 1:4, j in 1:4]
  m = EpidemicModel(PhyloILM, SI, Population(DataFrame(id=1:4)), fill(:S, 4), (0, 6),
                    (infection=SourceRates(0.24, weights),);
                    genetics=GeneticData(JC69(0.21), samples; root=-1.0))
  h = History(m.graph, m.initial, m.window,
              [Event(episode(i).id, i, :infection, dates[i]) for i in 1:4])
  fit = MCMC(m; hidden=Int[])
  options = [[0; findall(t -> t < dates[i], dates)] for i in 1:4]
  assignments = vec(collect(Iterators.product(options...)))
  links(z) = [Transmission(episode(i), z[i] == 0 ? nothing : episode(z[i])) for i in order]
  draws = [operator_draw(fit, h, links(z)) for z in assignments]
  @test length(assignments) == 24
  @test Pathogen._move_kind(JointIntroductions(), fit.problem) === :mh

  # Independently enumerate all proposal edges and their masses, including
  # the probability of selecting an infeasible pair and staying put.
  shared(z) = [(i,j) for j in 2:4 for i in 1:(j-1) if z[order[i]] == z[order[j]]]
  function proposal(z, w)
    changed = findall(k -> z[order[k]] != w[order[k]], 1:4)
    length(changed) == 2 || return 0.0
    i, j = changed
    a, b = order[i], order[j]
    z[a] == z[b] && w[a] == w[b] && (iszero(z[a]) || iszero(w[a])) || return 0.0
    destinations = iszero(z[a]) ? length(intersect(options[a], options[b])) - 1 : 1
    return inv(length(shared(z)) * destinations)
  end
  q = [proposal(z, w) for z in assignments, w in assignments]
  @test maximum(sum(q, dims=2)) <= 1 + eps()
  for power in (0., 0.3, 1.)
    problem = Pathogen._with_target(fit.problem, GeneticTarget(power))
    scores = [s.epidemic + s.source + s.observation + s.prior + power*s.genetic
              for s in (d.score for d in draws)]
    density = exp.(scores .- maximum(scores))
    density ./= sum(density)
    kernel = zeros(size(q))
    rejected = 0
    changed_genealogy = 0
    move = JointIntroductions()
    for x in eachindex(draws)
      draw, z = draws[x], assignments[x]
      pairs = shared(z)
      if isempty(pairs)
        work = LikelihoodWorkspace(m)
        @test apply_move(IntroductionTestRNG(0, nothing, 0.0), move, problem, draw, work) === draw
        @test work.outcome === :infeasible
      end
      for (rank, (i,j)) in enumerate(pairs)
        a, b = order[i], order[j]
        if isempty(setdiff(intersect(options[a], options[b]), [0]))
          work = LikelihoodWorkspace(m)
          @test apply_move(IntroductionTestRNG(rank, nothing, 0.0), move, problem, draw, work) === draw
          @test work.outcome === :infeasible
        end
      end
      for y in findall(>(0), q[x,:])
        target, w = draws[y], assignments[y]
        @test q[y,x] > 0
        i, j = findall(k -> z[order[k]] != w[order[k]], 1:4)
        rank = findfirst(==((i,j)), pairs)
        source = w[order[i]] == 0 ? nothing : episode(w[order[i]])
        acceptance = min(1.0, density[y] * q[y,x] / (density[x] * q[x,y]))
        kernel[x,y] = q[x,y] * acceptance
        work = LikelihoodWorkspace(m)
        if acceptance < 1 - 1e-8
          rejected += 1
          cache = Pathogen._genetic_cache(work, m, draw)
          frame = cache.accepted
          rng = IntroductionTestRNG(rank, source, acceptance + (1 - acceptance)*1e-4)
          @test apply_move(rng, move, problem, draw, work) === draw
          @test work.outcome === :rejected
          @test cache.accepted === frame && cache.proposed === nothing
        end
        rng = IntroductionTestRNG(rank, source, acceptance * (1 - 1e-4))
        next = apply_move(rng, move, problem, draw, work)
        @test work.outcome === :accepted
        @test next.history === h && next.sources == target.sources
        @test operator_scores_match(next.score, replay(fit, next))
        @test draw.sources == links(z)
        changed_genealogy += next.score.genetic != draw.score.genetic
      end
      kernel[x,x] = 1 - sum(kernel[x,:])
    end
    @test rejected > 0 && changed_genealogy > 0
    @test kernel' * density ≈ density
    flow = density .* kernel
    @test flow ≈ transpose(flow)
  end
end

function introduction_recurrence(; spark5=0.4, outside6=1.0)
  g = DiseaseGraph(:SIS)
  initial = [:I, :I, :I, :I, :S, :S, :S]
  rates = fill(0.6, 7, 7)
  rates[4,5] = 0.0
  weights = ones(7, 7)
  weights[3,6] = 0.0
  sparks, outside = fill(0.4, 7), ones(7)
  sparks[5], outside[6] = spark5, outside6
  m = EpidemicModel(TNILM, g, Population(DataFrame(id=1:7)), initial, (0, 4),
                    (acquire=SourceRates(sparks, rates), recover=0.6);
                    tnprior=TNPrior(outside, weights))
  h = History(g, initial, m.window, [Event(195,5,:acquire,1.0), Event(16,1,:recover,1.25),
                                    Event(200,1,:acquire,1.5), Event(196,5,:recover,1.75),
                                    Event(42,6,:acquire,2.0), Event(173,5,:acquire,3.0)])
  a, b = EpisodeID(5,195), EpisodeID(5,173)
  c, new_parent, entry = EpisodeID(6,42), EpisodeID(1,200), EpisodeID(2,0)
  links = [Transmission(b, entry), Transmission(new_parent, nothing),
           Transmission(c, entry), Transmission(a, entry)]
  fit = MCMC(m; hidden=Int[])
  return fit, operator_draw(fit, h, links), (a, b, c, new_parent, entry)
end

@testset "Joint introductions respect episode identities and support" begin
  fit, draw, (a, b, c, renewed, entry) = introduction_recurrence()
  m, h = fit.problem.model, draw.history
  @test Pathogen._introduction_sources(m, h, draw.parameters, a, c) == (true, [entry])
  external, parents = Pathogen._introduction_sources(m, h, draw.parameters, b, c)
  @test external && Set(parents) == Set([renewed, entry])
  @test JointIntroductions(pair=(6,5), episodes=(1,2)).episodes == (2,1)
  work = LikelihoodWorkspace(m)
  rng = IntroductionTestRNG(0, entry, 0.0)
  for move in (JointIntroductions(pair=(5,6), episodes=(1,1)),
               JointIntroductions(pair=(5,5), episodes=(2,1)))
    b_or_c = last(move.pair) == 5 ? b : c
    next = apply_move(rng, move, fit.problem, draw, work)
    @test work.outcome === :accepted
    @test next.history === h
    @test next.sources == [link.child in (a, b_or_c) ? Transmission(link.child, nothing) : link
                           for link in draw.sources]
    @test operator_scores_match(next.score, replay(fit, next))
    restored = apply_move(rng, move, fit.problem, next, work)
    @test restored.sources == draw.sources
    @test operator_scores_match(restored.score, draw.score)
  end

  # An episode can be absent, or have a different source from its partner.
  for move in (JointIntroductions(pair=(5,7)),
               JointIntroductions(pair=(5,6), episodes=(3,1)),
               JointIntroductions(pair=(1,6)))
    @test apply_move(StableRNG(20), move, fit.problem, draw, work) === draw
    @test work.outcome === :infeasible
  end
  @test_throws ArgumentError JointIntroductions(pair=(5,5))
  @test_throws ArgumentError JointIntroductions(pair=(5,5), episodes=(1,1))
  @test_throws ArgumentError JointIntroductions(pair=(6,5), episodes=(1,0))
  @test_throws ArgumentError JointIntroductions(episodes=(1,2))
  @test_throws ArgumentError apply_move(rng, JointIntroductions(pair=(5,8)), fit.problem, draw, work)

  for (spark5, outside6) in ((0.0, 1.0), (0.4, 0.0))
    blocked, before, _ = introduction_recurrence(; spark5=spark5, outside6=outside6)
    work = LikelihoodWorkspace(blocked.problem.model)
    move = JointIntroductions(pair=(5,6), episodes=(1,1))
    @test apply_move(rng, move, blocked.problem, before, work) === before
    @test work.outcome === :infeasible
  end

  start!(StableRNG(14), fit; history=h, sources=draw.sources)
  moves = (JointIntroductions(pair=(5,5), episodes=(1,2)), JointIntroductions())
  iterate!(StableRNG(15), fit, 4; moves=moves)
  @test all(==(:mh), move_diagnostics(fit).kind)
  @test all(d -> d.history.events == h.events && operator_scores_match(d.score, replay(fit, d)),
            first(fit.markov_chains).draws)
end
