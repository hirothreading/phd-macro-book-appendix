# One-sided and two-sided Laubach-Williams estimates of the US output gap, the deviation of real
# GDP from potential output in percent, quarterly, 1961Q1 to 2026Q3. From 2020 to 2024 the gap
# leaves out the direct effect of the COVID-19 pandemic on GDP, as the model estimates it.
# Used in the chapter on the New Keynesian model. Data: Federal Reserve Bank of New York,
# data/other/laubach_williams.csv.

include("laubach_williams.jl")

build_figure() =
    plot_one_and_two_sided("output_gap"; ylabel = "Output gap, percent", zero_line = true,
                           legend_position = :rb)
