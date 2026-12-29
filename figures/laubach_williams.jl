# The Laubach-Williams estimates for the US, and the figure that compares the one-sided and the
# two-sided estimates of a variable. Shared by the four figures of the natural rate of interest,
# which load it with `include`.

using BookCode, CSV, CairoMakie, DataFrames, Dates

const ESTIMATES_FILE = joinpath(@__DIR__, "..", "data", "other", "laubach_williams.csv")

"""
    load_laubach_williams() -> DataFrame

The estimates that the Federal Reserve Bank of New York published in November 2026, quarterly
from 1961Q1 to 2026Q3, in percent. The columns `rstar`, `trend_growth` and `output_gap` come
with the endings `_one_sided` (Kalman filter: observations up to the quarter) and `_two_sided`
(Kalman smoother: observations of the whole sample). `policy_rate` and `expected_inflation` are
inputs of the model: the federal funds rate (before 1965, the discount rate), and inflation
expectations. The parameters of the model are estimated on the whole sample.
"""
load_laubach_williams() = CSV.read(ESTIMATES_FILE, DataFrame; comment = "#")

"""
    plot_one_and_two_sided(variable; ylabel, zero_line = false, legend_position = :rt) -> Figure

Plot the one-sided and the two-sided estimates of `variable`, for example "rstar".
"""
function plot_one_and_two_sided(variable; ylabel, zero_line = false, legend_position = :rt)
    estimates = load_laubach_williams()
    years = decimal_year.(estimates.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel, xticks = 1960:10:2020)
    lines!(ax, years, estimates[:, variable * "_one_sided"];
           color = :blue, label = "One-sided (Kalman filter)")
    lines!(ax, years, estimates[:, variable * "_two_sided"];
           color = :red, label = "Two-sided (Kalman smoother)")
    zero_line && hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    axislegend(ax; position = legend_position)
    return fig
end
