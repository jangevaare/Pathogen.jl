using Pathogen, Test, CairoMakie
if !isdefined(@__MODULE__, :QuestionExamples)
  include(joinpath(@__DIR__, "..", "..", "docs", "examples", "questions", "answers.jl"))
end
@testset "One selection drives the time, roster and ancestry panels" begin
  fit = QuestionExamples.competing_histories()
  answer = posterior(fit, EpisodeCount(1); burnin=0)
  before = deepcopy(summary(answer))
  browser = explore(answer; return_controls=true)
  histories = selected_histories(answer)
  @test browser.selected[].state === first(histories).state
  @test browser.selected[].links === first(histories).state.transmissions
  browser.controls.draw[] = 2
  browser.controls.time[] = 3.75
  browser.controls.person[] = 2
  browser.controls.episode[] = 2
  @test browser.selected[].key == histories[2].key
  @test browser.selected[].links === histories[2].state.transmissions
  @test !isnothing(browser.selected[].genealogy)
  @test isequal(before, summary(answer))
  mktempdir() do directory
    for extension in ("svg", "png", "pdf")
      path = joinpath(directory, "linked." * extension)
      save(path, browser.figure)
      @test filesize(path) > 1000
    end
  end
end

@testset "The explorer starts on the person and episode in the question" begin
  fit = QuestionExamples.competing_histories()
  result = posterior(fit, InfectedBy(1, 2; episode=2, estimator=:draw); burnin=0)
  browser = explore(result; return_controls=true)
  @test browser.controls.person[] == 1
  @test browser.controls.episode[] == 2
  @test occursin("Retained sources", browser.heading[])
  @test occursin("illustrative histories", lowercase(browser.heading[]))
  @test browser.posterior.series === result.distribution
  browser.controls.draw[] = 2
  @test occursin("absent", browser.heading[])
  @test browser.posterior.series === result.distribution
  @test browser.selected[].key == (chain=2,sweep=0)
  @test_throws ArgumentError explore(result; thin=2)
end

@testset "A measured source estimate stays fixed when browsing assigned parents" begin
  result = QuestionExamples.second_episode(; sweeps=16)
  fit = result.fit
  @test fit.plan.assessment.rounds > 0
  table = only(eachrow(posterior_estimates(fit)))
  rank = only(eachrow(filter(r -> r.source == 2, source_ranking(result))))
  matrix = only(eachrow(filter(r -> r.recipient == 1 && r.source == 2,
                               transmission_probabilities(result))))
  browser = explore(result; return_controls=true)
  @test browser.controls.person[] == 1
  @test browser.controls.episode[] == rank.episode == matrix.episode == 2
  @test table.estimator === rank.estimator === matrix.estimator === result.estimator
  @test matrix.occurrence ≈ rank.occurrence ≈ browser.posterior.answer.occurrence ≈ 1.
  @test matrix.probability ≈ rank.probability ≈ table.estimate ≈ first(browser.posterior.layers.conditional)
  @test isequal(browser.posterior.answer, summary(result))
  rows = selected_histories(result)
  fixed_panel = browser.posterior.axis
  for draw in (1, length(rows))
    browser.controls.draw[] = draw
    @test browser.posterior.axis === fixed_panel
    @test browser.posterior.series === result.distribution
    @test browser.selected[].state === rows[draw].state
    @test browser.selected[].links === rows[draw].state.transmissions
    @test browser.selected[].key == rows[draw].key
    @test length(browser.selected[].links) == 2
  end
end
