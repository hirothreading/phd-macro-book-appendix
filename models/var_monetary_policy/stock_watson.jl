# The recursive VAR of Stock and Watson (2001) in inflation, unemployment and the federal funds
# rate, with two orderings of the variables.

include("../var/var.jl")
include("../var/plots.jl")
using DataFrames, Dates

const FIRST_QUARTER = Date(1960, 1, 1)
const LAST_QUARTER = Date(2000, 10, 1)
const LAGS = 4
const PERIODS = 24

const NAMES = (inflation = "Inflation", unemployment = "Unemployment", funds_rate = "Interest rate")

"""
    stock_watson_data(order) -> Matrix

Quarterly data with the variables in the columns in the given order. Inflation is 400 times the
log change of the GDP price index, and the other two are averages of monthly rates. The first
`LAGS` rows are the quarters before `FIRST_QUARTER`.
"""
function stock_watson_data(order)
    prices = rename!(load_fred("GDPCTPI"), :value => :price)
    prices.inflation = [missing; 400 * diff(log.(prices.price))]
    unemployment = rename!(quarterly_average(load_fred("UNRATE")), :value => :unemployment)
    funds_rate = rename!(quarterly_average(load_fred("FEDFUNDS")), :value => :funds_rate)
    data = innerjoin(prices, unemployment, funds_rate; on = :date)
    filter!(:date => date -> FIRST_QUARTER - Month(3 * LAGS) <= date <= LAST_QUARTER, data)
    return Matrix{Float64}(data[:, collect(order)])
end

"""
    stock_watson_responses(order) -> (; estimate, lower, upper)

Responses to shocks of one standard deviation when the variables have the given order, with a
band of one standard error on each side. The dimensions are those of `responses`.
"""
function stock_watson_responses(order)
    var, _ = VARmodel(stock_watson_data(order), LAGS)
    estimate = responses(var, "short"; periods = PERIODS)
    draws = bootstrap_responses(var, "short"; periods = PERIODS)
    return (; estimate, standard_error_band(estimate, draws; width = 1)...)
end

"""
    plot_stock_watson(order) -> Figure

One row for each shock and one column for each response, always in the order of `NAMES`, so that
the figures for two orderings can be compared panel by panel.
"""
function plot_stock_watson(order)
    (; estimate, lower, upper) = stock_watson_responses(order)
    position(name) = findfirst(==(name), order)
    panels = [(; title = shock == :inflation ? NAMES[variable] : "",
               path = estimate[:, position(variable), position(shock)],
               lower = lower[:, position(variable), position(shock)],
               upper = upper[:, position(variable), position(shock)])
              for shock in keys(NAMES) for variable in keys(NAMES)]
    return response_grid(panels; ylabels = ["$name shock" for name in NAMES])
end
