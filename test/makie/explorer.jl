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
