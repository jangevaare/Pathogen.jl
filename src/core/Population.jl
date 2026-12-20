"""
    Population(risks[, distances])

Supply a data frame with one row for every person, animal or plant in the
roster, including those with no observations. Row numbers identify the
same individuals in the initial states, events and observations. Columns
can hold predictors such as age or location. The model uses a predictor
only if a rate or observation rule reads it.

The optional array `distances` holds pair covariates for your risk
functions. `Population(risks)` leaves it as `nothing`. Keep the roster and
the supplied values fixed during a simulation or fit.
"""
struct Population{R <: AbstractDataFrame, D <: Union{Nothing, AbstractArray}}
  risks::R
  distances::D
end

Population(risks) = Population(risks, nothing)

function individuals(x::Population)
  return size(x.risks, 1)
end

function Base.show(io::IO, x::Population)
  return print(io, "Population object (n=$(individuals(x)))")
end
