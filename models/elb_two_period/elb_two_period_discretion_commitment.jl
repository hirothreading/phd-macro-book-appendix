# Optimal policy at the effective lower bound in the two-period model: the interest rate, the output
# gap, inflation and the loss of each period under discretion and under commitment. Used in the
# chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    m = TwoPeriodModel()
    policies = [("Discretion", discretion(m), :blue, :circle, :solid),
                ("Commitment", commitment(m), :red, :utriangle, :dash)]
    total = loss(m, discretion(m))

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 480))
    axis(row, column, title, ylabel) = Axis(fig[row, column]; title, ylabel, xticks = 0:3,
                                            xlabel = row == 2 ? "Period" : "")
    rate = axis(1, 1, "Policy Rate", "Percent per year")
    gap = axis(1, 2, "Output Gap", "Percent")
    inflation = axis(2, 1, "Inflation", "Percent per year")
    losses = Axis(fig[2, 2]; title = "Loss", ylabel = "Percent of discretion loss",
                  xlabel = "Period", xticks = (1:3, ["1", "2", "Both"]))

    # The steady state before the shock (period 0) and after it (period 3).
    lines!(rate, 0:3, 400 * [m.ρ, m.r₁, m.ρ, m.ρ]; color = :gray50, linestyle = :dot,
           label = "Efficient real rate")
    foreach(ax -> hlines!(ax, 0; color = :black, linewidth = 0.6), (rate, gap, inflation))
    for (j, (label, s, color, marker, linestyle)) in enumerate(policies)
        style = (; color, marker, linestyle, markersize = 9, label)
        scatterlines!(rate, 0:3, 400 * [m.ρ; s.i; m.ρ]; style...)
        scatterlines!(gap, 0:3, 100 * [0; s.x; 0]; style...)
        scatterlines!(inflation, 0:3, 400 * [0; s.π; 0]; style...)
        by_period = 100 * period_losses(m, s) / total
        barplot!(losses, (1:3) .+ 0.36 * (j - 1.5), [by_period; sum(by_period)]; width = 0.34, color)
    end
    ylims!(losses, 0, 110)
    Legend(fig[3, 1:2], rate; orientation = :horizontal, framevisible = false)
    return fig
end
