module Notifications

using Pathogen, CSV
using DataFrames, Distributions

function read_counts()
    data = CSV.read(joinpath(@__DIR__, "daily.csv"), DataFrame; types=Dict(:date => String))
    @assert length(unique(data.date)) == nrow(data) == 53 && issorted(data.date)
    @assert sum(data.local_cases) == 1183
    @assert sum(data.overseas) == 1729 && sum(data.interstate) == 65
    data
end

# These symmetric weights are an illustration, with mean lag five days.
# The observations are notifications. The lags do not correct their delays.
function scenarios()
    counts = read_counts()
    cases = counts.local_cases
    arrivals = counts.overseas .+ counts.interstate
    lags = [1,2,3,4,5,4,3,2,1] ./ 25
    calculate(x, imports) = estimate_Rt(x, lags; imported=imports, window=7,
                                        prior=Gamma(4.0, 0.5))
    function attach_dates(result)
        # All nine lags are available from day ten onwards. The first
        # complete seven-day window ends on day 16 (24 March).
        @assert all(==(:incomplete), result.status[1:9])
        @assert all(==(:ok), result.status[10:end])
        complete = result[10:end, :]
        insertcols!(complete, 1, :date => counts.date[Int.(complete.right)])
    end
    separate = attach_dates(calculate(cases, arrivals))
    combined = attach_dates(calculate(cases .+ arrivals, zero(arrivals)))
    excluded = attach_dates(calculate(cases, zero(arrivals)))
    @assert all(separate.pressure .≈ combined.pressure)
    @assert separate.local_cases == excluded.local_cases
    return (; separate, combined, excluded)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    for (label, data) in pairs(Notifications.scenarios())
        println(label)
        display(data[data.date .== "2020-03-25", [:date,:local_cases,:imported,:pressure,:Rt,:lower,:upper]])
    end
end
