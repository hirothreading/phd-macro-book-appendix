# One-sided and two-sided Laubach-Williams estimates of the trend growth rate of US potential
# output, quarterly, 1961Q1 to 2026Q3, in percent a year.
# Used in the chapter on the New Keynesian model. Data: Federal Reserve Bank of New York,
# data/other/laubach_williams.csv.

include("laubach_williams.jl")

build_figure() =
    plot_one_and_two_sided("trend_growth"; ylabel = "Potential output growth, percent a year")
