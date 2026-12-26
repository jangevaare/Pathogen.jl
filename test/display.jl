# This test backend accepts the series data and no custom keywords.
# Recipes with keyword arguments ask the backend which keys to forward.
if !applicable(Pathogen.RecipesBase.is_key_supported, :transmissions)
  Pathogen.RecipesBase.is_key_supported(::Symbol) = false
end

@testset "Re-exported distribution functions" begin
  @test Pathogen.probs === Pathogen.Distributions.probs
end

@testset "Trace plot input indices" begin
  recipe = Pathogen.RecipesBase.apply_recipe
  models = [JC69(0.1), JC69(0.3), JC69(0.5)]
  attrs = Dict{Symbol, Any}
  trace = which(recipe, (attrs, UnitRange{Int}, typeof(models)))
  curve = which(recipe, (attrs, Events{SI}, Vector{Float64}))
  @test typeintersect(trace.sig, curve.sig) === Union{}
  for (selection, expected) in ((2, [2]), (1:2, [1, 2]), ([3, 1], [3, 1]),
                                (Bool[true, false, true], [1, 3]), (Colon(), [1, 2, 3]))
    series = recipe(attrs(), selection, models)
    @test length(series) == 1
    indices, points = first(series).args
    @test collect(indices) == expected
    @test points == reshape([0.1, 0.3, 0.5][expected], :, 1)
  end
  @test_throws BoundsError recipe(attrs(), Bool[true, false], models)
  @test_throws ArgumentError recipe(attrs(), true, models)
  parameters = [RiskParameters{SI}([x], Int[], Int[], Int[]) for x in 1:3]
  @test convert(Matrix{Float64}, parameters) isa Matrix{Float64}
  @test size(convert(Matrix{Float64}, parameters[1:0])) == (0, 0)
  @test isempty(first(recipe(attrs(), falses(3), parameters)).args[2])
  @test first(recipe(attrs(), [3, 1], parameters)).plotattributes[:seriestype] == :path
  @test_throws DimensionMismatch convert(Matrix{Float64}, [parameters[1], RiskParameters{SI}([2, 3], Int[], Int[], Int[])])
end

@testset "Plot coordinates and histogram bins" begin
  recipe = Pathogen.RecipesBase.apply_recipe
  events = Events{SI}([0.5, 2.5, NaN])
  times = [0.0, 0.25, 2.0, 5.0]
  line = first(recipe(Dict{Symbol, Any}(), events, State_I, times))
  @test line.args == (times, [0, 0, 1, 2])
  curve = first(recipe(Dict{Symbol, Any}(), events, :I, 0.0, 5.0))
  obs = EventObservations{SI}([0.5, 2.5, NaN])
  reports = first(recipe(Dict{Symbol, Any}(), obs, :I, 0.0, 5.0))
  @test curve.args == reports.args
  @test reports.plotattributes[:yguide] == "Reported individuals"
  @test curve.plotattributes[:yguide] == "Individuals"
  band = first(recipe(Dict{Symbol, Any}(), [events], :I, times))
  for key in (:linecolor, :linestyle)
    @test reports.plotattributes[key] == curve.plotattributes[key] == band.plotattributes[key]
  end
  @test band.plotattributes[:fillcolor] == curve.plotattributes[:linecolor]
  @test band.plotattributes[:linealpha] == 1.0
  @test first(band.args)[1:4] == collect(zip(times, [0, 0, 1, 2]))
  @test_throws ArgumentError Pathogen._epidemic_curve(events, State_I, 3.0, 1.0)
  for (dist, expected) in ((TNDistribution(zeros(2), zeros(2, 2)), Float64[]),
                           (TNDistribution([1.0, 0.0], zeros(2, 2)), [0.0]),
                           (TNDistribution([1.0, 0.0], [0.0 1.0; 0.0 0.0]), [1.0, 0.0]))
    histogram = first(recipe(Dict{Symbol, Any}(), dist))
    @test histogram.args[1] == expected
    bins = histogram.plotattributes[:bins]
    @test first(bins) == -0.5
    @test length(bins) >= 2
    @test all(x -> x < last(bins), expected)
  end
end

@testset "Network plots group disjoint links of equal opacity" begin
  pop = Population(DataFrame(x=[1, 2, 3], y=[0.2, 0.4, 0.8]))
  weights = [0.0 0.25 0.75; 0.0 0.0 0.0; 0.25 0.0 0.0]
  paths = Pathogen._network_paths(TNDistribution(zeros(3), weights), pop)
  @test length(paths) == 2
  # NaN breaks prevent a line between the end of one link and the next.
  @test isequal(paths[0.25], ([1.0, 3.0, NaN, 2.0, 1.0, NaN],
                              [0.2, 0.8, NaN, 0.4, 0.2, NaN]))
  @test isequal(paths[0.75], ([3.0, 1.0, NaN], [0.8, 0.2, NaN]))
  @test isempty(Pathogen._network_paths(TNDistribution(zeros(3), zeros(3, 3)), pop))
  @test_throws DimensionMismatch Pathogen._network_paths(TNDistribution(zeros(2), zeros(2, 2)), pop)
end

@testset "State labels and plot colors" begin
  @test (State_S, State_E, State_I, State_R) == (:S, :E, :I, :R)
  @test DiseaseState === Symbol
  for S in (SI, SIR, SEI, SEIR)
    styles = [Pathogen._state_style(S, state) for state in convert(Tuple, S)]
    @test length(unique([s.shape for s in styles])) == length(styles)
    @test length(unique([s.line for s in styles])) == length(styles)
    @test length(unique([s.color for s in styles])) == length(styles)
    for state in convert(Tuple, S)
      @test Pathogen._state_style(S, state) == Pathogen._state_style(DiseaseGraph(S), state)
    end
  end

  # Check the relative luminance of the default sRGB lines on plain
  # black and white backgrounds. Thin lines can still need more contrast.
  function linear_channel(h)
    x = parse(Int, h; base=16)/255
    x <= 0.04045 ? x/12.92 : ((x+0.055)/1.055)^2.4
  end
  for colour in Pathogen._plot_colours
    r, g, b = (linear_channel(colour[j:j+1]) for j in (2,4,6))
    light = 0.2126r + 0.7152g + 0.0722b
    @test min(1.05/(light+0.05), (light+0.05)/0.05) >= 3
  end
  styles = Pathogen._style.(1:10)
  @test length(unique([(s.shape, s.color) for s in styles])) == length(styles)
  @test length(unique([(s.line, s.color) for s in styles])) == length(styles)

  # Confirm dispatch without requiring a plotting backend.
  recipe = Pathogen.RecipesBase.apply_recipe
  @test which(recipe, (Dict{Symbol, Any}, TNDistribution, Population)).module === Pathogen
end

@testset "Plots for recurrent infections" begin
  g = DiseaseGraph(:SIS)
  h = History(g, [:S, :S, :S], (0,6), [Event(1,1,:acquire,1.0), Event(2,2,:acquire,2.0),
                                       Event(3,1,:recover,3.0), Event(4,1,:acquire,4.0)])
  a, b, c = EpisodeID(1,1), EpisodeID(2,2), EpisodeID(1,4)
  links = [Transmission(a,nothing), Transmission(b,a), Transmission(c,b)]
  spells, edges, markers = Pathogen._timeline(h, [2,1], links)
  @test markers[:outside] == ([1.0],[2.0])
  @test markers[:source] == ([2.0,4.0],[2.0,1.0])
  @test markers[:acquired] == ([2.0,4.0],[1.0,2.0])
  @test isequal(edges, ([2.,2.,NaN,4.,4.,NaN], [2.,1.,NaN,1.,2.,NaN]))
  @test isequal(spells[:I][1], [2.,6.,NaN,1.,3.,NaN,4.,6.,NaN])
  @test Pathogen._timeline(h, [1], links)[3][:other] == ([4.],[1.])
  @test isempty(Pathogen._timeline(h, [3], nothing)[2][1])
  @test_throws ArgumentError Pathogen._timeline(h, [1,1], nothing)
  @test_throws ArgumentError Pathogen._timeline(h, [1], links[1:2])
  @test_throws ArgumentError Pathogen._timeline(h, Int[], links)
  @test_throws ArgumentError Pathogen._timeline(h, trues(3), links)

  # Someone infected on entry can transmit, with no acquisition marker
  # of their own. A later recipient can also transmit at a tied date.
  tied = History(DiseaseGraph(SI), [:I,:S,:S], (0.,3.),
                 [Event(1,2,:infection,1.), Event(2,3,:infection,1.)]; ties=:course)
  parents = [Transmission(EpisodeID(2,1),EpisodeID(1,0)),
             Transmission(EpisodeID(3,2),EpisodeID(2,1))]
  _, _, points_at_tie = Pathogen._timeline(tied, 1:3, parents)
  @test points_at_tie[:source] == ([1.,1.],[1.,2.])
  @test points_at_tie[:acquired] == ([1.,1.],[2.,3.])
  @test isempty(points_at_tie[:outside][1])
  @test Pathogen._epidemic_curve(tied, :I) == ([0.,1.,3.], [1,3,3])
  # A same-day infection and removal can leave the total unchanged.
  same = History(DiseaseGraph(SIR), [:I,:S], (0.,3.),
                 [Event(1,2,:infection,1.), Event(2,1,:removal,1.)]; ties=:course)
  @test Pathogen._epidemic_curve(same, :I) == ([0.,1.,3.], [1,1,1])
  dates = Events{SIR}([-Inf,1.],[1.,NaN])
  @test Pathogen._epidemic_curve(dates, :I, 0., 3.) == ([0.,1.,3.], [1,1,1])

  pop = Population(DataFrame(x=[0,1,2],y=[1,1,1]))
  recipe = Pathogen.RecipesBase.apply_recipe
  plain = first(recipe(Dict{Symbol,Any}(), pop))
  @test plain.plotattributes[:ylims] == (0.5,1.5)
  compact = recipe(Dict{Symbol,Any}(), pop, Events{SI}([NaN,2.0,NaN]), 3)
  points = recipe(Dict{Symbol, Any}(), pop, h, 3)
  for i in eachindex(points)
    @test compact[i].args == points[i].args
    @test compact[i].plotattributes[:label] == points[i].plotattributes[:label]
    @test compact[i].plotattributes[:markershape] == points[i].plotattributes[:markershape]
  end
  @test points[1].args[1] == [0.,2.]
  @test points[2].args[1] == [1.]
  @test points[2].plotattributes[:ylims] == (0.5,1.5)
  @test points[2].plotattributes[:markershape] != points[1].plotattributes[:markershape]
  @test_throws DimensionMismatch recipe(Dict{Symbol, Any}(), Population(DataFrame(id=1:2)), h, 3)
  @test_throws ArgumentError recipe(Dict{Symbol, Any}(), pop, h, 7)

  request = first(recipe(Dict{Symbol,Any}(), h, links))
  @test request.args == (h, 1:3)
  rows = recipe(request.plotattributes, request.args...)
  markers_by_name = Dict(row.plotattributes[:label] => row for row in rows
                         if row.plotattributes[:seriestype] == :scatter)
  origin = markers_by_name["Source"]
  child = markers_by_name["Acquisition"]
  @test origin.args[1] == child.args[1]
  directions = zip(origin.args[1], origin.args[2], child.args[2])
  @test sort(collect(directions)) == [(2.0,1.0,2.0), (4.0,2.0,1.0)]
  @test origin.plotattributes[:markersize] > child.plotattributes[:markersize]
  @test markers_by_name["External source"].plotattributes[:markershape] == :diamond
  @test origin.plotattributes[:markercolor] == :white
  @test child.plotattributes[:markercolor] == :black
  # On dark backgrounds the hollow end should still mark the source.
  dark = recipe(Dict{Symbol,Any}(:transmissions=>links, :linkcolor=>:white,
                                  :sourcefill=>:black), h, 1:3)
  colours = Dict(r.plotattributes[:label] => r.plotattributes for r in dark)
  @test colours[""][:linecolor] == :white
  @test colours["Source"][:markercolor] == :black
  @test colours["Source"][:markerstrokecolor] == :white
  @test colours["Acquisition"][:markercolor] == :white
  subset = recipe(Dict{Symbol,Any}(:transmissions=>links), h, [1])
  @test last(subset).plotattributes[:markershape] == :utriangle
  @test last(subset).args == ([4.0],[1.0])

  names = [:susceptible, :I, :ward, :admitted, :R, :clinic, :home, :unsure, :recovered]
  styles = [Pathogen._style(Pathogen._style_index(names, s)) for s in names]
  @test length(unique(styles)) == length(names)
  @test length(unique([x.shape for x in styles])) == length(names)
  @test_throws ArgumentError Pathogen._style_index(names, :absent)
  @test_throws ArgumentError Pathogen._style_index(names, :S)
  @test Pathogen._style_index(names, :susceptible) == 1
  @test Pathogen._style_index(names, :ward) == 4
  @test_throws ArgumentError recipe(Dict{Symbol, Any}(), h, :absent)
  curve = first(recipe(Dict{Symbol,Any}(:seriescolor => :gray, :linestyle => :solid), h, :S))
  @test curve.plotattributes[:linecolor] === :gray
  @test curve.plotattributes[:linestyle] === :solid
end

@testset "Named traces use completed sweeps" begin
  g = DiseaseGraph(:SIS)
  m = EpidemicModel(ILM, g, Population(DataFrame(id=[1])), [:S], (0.,1.),
                    (acquire=RateFormula(:beta), recover=1.0))
  fit = MCMC(m; parameters=(beta=0.1,), priors=(beta=Gamma(1,1),), hidden=Int[])
  rng = StableRNG(438)
  start!(rng, fit, 2; history=History(g,m.initial,m.window))
  iterate!(rng, fit, 6; moves=(RateGibbs(:beta),), save_every=2)
  paths = Pathogen._parameter_traces(fit, :beta, 1, 2)
  @test length(paths) == 2
  recipe = Pathogen.RecipesBase.apply_recipe
  trace = recipe(Dict{Symbol,Any}(:thin=>2), :beta, fit)
  @test [series.args for series in trace] == paths
  @test first(trace).plotattributes[:xguide] == "Completed sweep"
  @test first(trace).plotattributes[:linestyle] != last(trace).plotattributes[:linestyle]
  band = first(recipe(Dict{Symbol,Any}(:seriescolor=>:gray), fit, :S, [0.,1.]))
  @test band.plotattributes[:fillcolor] == band.plotattributes[:linecolor] == :gray
  @test first(band.args) == [(0.,1.),(1.,1.),(1.,1.),(0.,1.)]
  @test paths[1][1] == [2,6]
  @test paths[2][2] == history_draws(fit,1;thin=2).beta[3:4]
  @test_throws ArgumentError Pathogen._parameter_traces(fit, :unknown, 1, 1)
end

# A fitted one-pass course can show both risk and clock traces.
function check_phylo_recipes(fit)
  recipe = Pathogen.RecipesBase.apply_recipe
  chains = fit.markov_chains
  k = length(first(chains).risk_parameters[1])
  risk = recipe(Dict{Symbol,Any}(), 1:3, 1, fit)
  clock = recipe(Dict{Symbol,Any}(), 1:3, k+1, fit)
  @test length(risk) == length(clock) == length(chains)
  @test risk[1].plotattributes[:linestyle] != risk[2].plotattributes[:linestyle]
  for (i, chain) in enumerate(chains)
    @test clock[i].plotattributes[:seriescolor] == risk[i].plotattributes[:seriescolor]
    @test clock[i].args[2] == [s[1] for s in chain.substitution_model[1:3]]
  end
  # Pooling the fitted chains should give the same band as pooling
  # their saved histories by hand.
  times = [0.0, 1.0]
  band = first(recipe(Dict{Symbol,Any}(:burnin=>1), fit, :I, times))
  events = vcat([c.events[2:end] for c in chains]...)
  @test first(band.args) == Pathogen._epidemic_curve_distribution(events, :I, times)
  @test band.plotattributes[:fillcolor] == Pathogen._state_style(SEIR, :I).color
  @test band.plotattributes[:linealpha] == 1.0

  # Check both edges against the pointwise counts in the saved draws.
  for (k, t) in enumerate(times)
    counts = [Pathogen._count_by_state(e, :I, t) for e in events]
    lo, hi = quantile(counts, [0.025, 0.975])
    @test first(band.args)[k][2] ≈ lo
    @test first(band.args)[end-k+1][2] ≈ hi
  end

  separate = recipe(Dict{Symbol,Any}(:bychain=>true, :burnin=>1), fit, :I, times)
  @test length(separate) == length(chains)
  for (i, request) in enumerate(separate)
    series = first(recipe(request.plotattributes, request.args...))
    attrs = series.plotattributes
    @test attrs[:label] == "I (chain $i)"
    @test attrs[:linecolor] == risk[i].plotattributes[:seriescolor]
    @test attrs[:linestyle] == risk[i].plotattributes[:linestyle]
    @test attrs[:fillcolor] == band.plotattributes[:fillcolor]
    @test first(series.args) == Pathogen._epidemic_curve_distribution(chains[i].events[2:end], :I, times)
  end
end
