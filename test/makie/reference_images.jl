# A coarse grayscale reference is insensitive to antialiasing at the edges
# of glyphs. Exact probabilities, dates and denominators are tested separately.
using Test, Pathogen, CairoMakie

function grayscale_reference(figure, columns=40, rows=24)
  image = Makie.colorbuffer(figure; px_per_unit=1)
  height, width = size(image)
  intensities = zeros(Int, rows, columns)
  for column in axes(intensities, 2), row in axes(intensities, 1)
    x = (1 + (column-1)*width ÷ columns):(column*width ÷ columns)
    y = (1 + (row-1)*height ÷ rows):(row*height ÷ rows)
    patch = @view image[y, x]
    luminance = sum(patch) do stored_color
      # Cairo may store a pixel as one packed integer. Convert it before reading its channels.
      pixel = Makie.RGBf(stored_color)
      0.2126 * Float64(pixel.r) + 0.7152 * Float64(pixel.g) + 0.0722 * Float64(pixel.b)
    end
    intensities[row, column] = round(Int, 255 * luminance / length(patch))
  end
  return intensities
end

function compare_reference(figure, name)
  pixels = grayscale_reference(figure)
  path = joinpath(@__DIR__, "references", name * ".pgm")
  if get(ENV, "PATHOGEN_UPDATE_REFERENCES", "false") == "true"
    open(path, "w") do file
      println(file, "P2")
      println(file, size(pixels,2), " ", size(pixels,1))
      println(file, "255")
      for row in eachrow(pixels)
        println(file, join(row, " "))
      end
    end
  end
  lines = readlines(path)
  @test lines[1:3] == ["P2", "40 24", "255"]
  expected = parse.(Int, split(join(lines[4:end], " ")))
  difference = abs.(expected .- vec(transpose(pixels)))
  @test sum(difference) / length(difference) < 7
  @test count(>(55), difference) < length(difference) ÷ 20
end

@testset "Question panels remain legible at different sizes" begin
  fit = QuestionExamples.two_introductions()
  result = posterior(fit, IntroductionCount(); burnin=0)
  fonts = (regular="TeX Gyre Heros Makie", bold="TeX Gyre Heros Makie Bold")
  for (width, name) in ((480, "narrow"), (800, "wide"))
    figure = Figure(size=(width, 420), fonts=fonts)
    handles = posteriorplot!(figure[1,1], result; wrap=width ÷ 12)
    @test handles.series.probabilities ≈ [0.25, 0.50, 0.25]
    compare_reference(figure, name)
  end
  with_theme(theme_dark()) do
    figure = Figure(size=(600, 460))
    handles = posteriorplot!(figure[1,1], result; wrap=38)
    @test !isempty(handles.axis.title[])
    @test maximum(grayscale_reference(figure)) > 50
  end
end
