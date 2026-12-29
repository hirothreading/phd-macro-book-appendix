# Historical decomposition of US GDP growth per head, 1966 to 2004, in the model of Smets and
# Wouters (2007) at the posterior mode. Growth is measured from the fourth quarter of a year to
# the fourth quarter of the next, in deviation from trend. The bars are the contributions of the
# shocks, and the dots are growth itself, which is the sum of the bars and of the effect of the
# state of the economy before 1966. Reads the contributions that
# run_smets_wouters_2007.m writes.

using BookCode, CairoMakie, CSV, DataFrames

const GROUPS = [
    ("Productivity", ["eta_a"], (:gray, 0.5)),
    ("Demand", ["eta_b", "eta_g", "eta_i"], (:orange, 0.75)),
    ("Monetary policy", ["eta_r"], (:green, 0.6)),
    ("Mark-ups", ["eta_p", "eta_w"], (:blue, 0.45)),
]

"One row per year: the sum of the contributions to growth in its four quarters, by group."
function annual_contributions()
    quarterly = CSV.read(joinpath(@__DIR__, "results", "gdp_growth_decomposition.csv"), DataFrame)
    annual = combine(groupby(quarterly, :year), Not(:year, :quarter) .=> sum; renamecols = false)
    contributions = DataFrame(year = annual.year)
    for (group, shocks, _) in GROUPS
        contributions[!, group] = sum(annual[!, shock] for shock in shocks)
    end
    contributions.growth = sum(eachcol(select(annual, Not(:year))))
    return contributions
end

function build_figure()
    annual = annual_contributions()
    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percentage points", xticks = 1966:4:2004)
    # Positive contributions are stacked above zero and negative ones below.
    above, below = zeros(nrow(annual)), zeros(nrow(annual))
    for (group, _, color) in GROUPS
        contribution = annual[!, group]
        bottom = ifelse.(contribution .>= 0, above, below)
        barplot!(ax, annual.year, bottom + contribution; fillto = bottom, color, label = group,
                 gap = 0.3, strokewidth = 0.5)
        above += max.(contribution, 0)
        below += min.(contribution, 0)
    end
    hlines!(ax, 0; color = :black, linewidth = 1)
    scatter!(ax, annual.year, annual.growth; color = :black, markersize = 7,
             label = "GDP growth, deviation from trend")
    xlims!(ax, 1965.2, 2004.8)
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
