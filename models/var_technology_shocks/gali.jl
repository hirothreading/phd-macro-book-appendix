# The VAR of Galí (1999) in the growth of productivity and hours. Only the technology shock has a
# long-run effect on productivity.

include("../var/var.jl")
include("../var/plots.jl")
using Dates

const FIRST_QUARTER = Date(1948, 1, 1)
const LAST_QUARTER = Date(1994, 10, 1)
const LAGS = 4
const PERIODS = 12
const SHOCKS = (technology = 1, nontechnology = 2)

"""
    gali_data() -> Matrix

The growth of productivity, Δln(yₜ/hₜ), and of hours, Δln(hₜ), in percent a quarter. Productivity is
real GDP divided by hours worked in the non-farm business sector.
"""
function gali_data()
    levels = load_fred(:gdp => "GDPC1", :hours => "HOANBS";
                       first_date = FIRST_QUARTER, last_date = LAST_QUARTER)
    return 100 * [diff(log.(levels.gdp ./ levels.hours)) diff(log.(levels.hours))]
end

"""
    level_responses(growth) -> Array

Responses of the levels of productivity, output and hours, from responses of the growth of
productivity and hours. The levels are the cumulated growth rates, and output is the sum of
productivity and hours, in logs.
"""
function level_responses(growth)
    levels = cumsum(growth; dims = 1)
    productivity, hours = selectdim(levels, 2, 1:1), selectdim(levels, 2, 2:2)
    return cat(productivity, productivity + hours, hours; dims = 2)
end

"""
    gali_responses() -> (; estimate, lower, upper)

Responses of productivity, output and hours, in percent, to shocks of one standard deviation,
with a band of two standard errors on each side. The third dimension is the shock, as in `SHOCKS`.
"""
function gali_responses()
    var, _ = VARmodel(gali_data(), LAGS)
    estimate = level_responses(responses(var, "long"; periods = PERIODS))
    draws = level_responses(bootstrap_responses(var, "long"; periods = PERIODS))
    return (; estimate, standard_error_band(estimate, draws; width = 2)...)
end

"""
    plot_gali(shock) -> Figure

The responses to one of the `SHOCKS`.
"""
function plot_gali(shock)
    (; estimate, lower, upper) = gali_responses()
    j = SHOCKS[shock]
    panels = [(; title, path = estimate[:, i, j], lower = lower[:, i, j], upper = upper[:, i, j])
              for (i, title) in enumerate(["Productivity", "Output", "Hours"])]
    return response_grid(panels; ylabels = ["Percent"])
end
