# Forecast error variance decomposition of output, inflation and the federal funds rate in the
# model of Smets and Wouters (2007), at the posterior mode: the shares of the seven shocks at
# horizons of 1 to 100 quarters. Reads the shares that
# run_smets_wouters_2007.m writes.

using BookCode, CairoMakie, CSV, DataFrames

# From the bottom of each bar to the top.
const SHOCKS = [
    ("eta_w", "Wage mark-up", (:blue, 0.35)),
    ("eta_p", "Price mark-up", (:navy, 0.85)),
    ("eta_a", "Productivity", (:gray, 0.35)),
    ("eta_b", "Risk premium", (:orange, 0.75)),
    ("eta_i", "Investment", (:red, 0.6)),
    ("eta_g", "Exogenous spending", (:green, 0.55)),
    ("eta_r", "Monetary policy", (:gold, 0.55)),
]
const VARIABLES = ["Y" => "Output", "pi" => "Inflation", "R" => "Federal funds rate"]

function build_figure()
    shares = CSV.read(joinpath(@__DIR__, "results", "variance_decomposition.csv"), DataFrame)
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 380))
    for (column, (variable, title)) in enumerate(VARIABLES)
        rows = shares[shares.variable .== variable, :]
        ax = Axis(fig[1, column]; title, xlabel = "Horizon, quarters",
                  xticks = (1:nrow(rows), string.(rows.horizon)),
                  ylabel = column == 1 ? "Percent of forecast error variance" : "",
                  yticklabelsvisible = column == 1)
        for (k, (shock, label, color)) in enumerate(SHOCKS)
            bottom = sum(rows[!, name] for (name, _, _) in SHOCKS[1:k-1]; init = zeros(nrow(rows)))
            barplot!(ax, 1:nrow(rows), bottom + rows[!, shock]; fillto = bottom, color, label,
                     gap = 0.35, strokewidth = 0.5)
        end
        limits!(ax, 0.4, nrow(rows) + 0.6, 0, 100)
    end
    # The order of the legend is that of the bars, from the top.
    entries = [PolyElement(; color, strokewidth = 0.5) for (_, _, color) in reverse(SHOCKS)]
    labels = [label for (_, label, _) in reverse(SHOCKS)]
    Legend(fig[2, 1:3], entries, labels; orientation = :horizontal, nbanks = 2,
           framevisible = false)
    return fig
end
