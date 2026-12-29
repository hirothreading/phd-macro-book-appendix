# Interest rate rules at the effective lower bound in the two-period model: the interest rate, the
# output gap and inflation under five rules and under commitment, and the position of each rule on
# the curve that relates the loss to the interest rate of period 2. Used in the chapter on the
# effective lower bound.

using BookCode, CairoMakie

include("model.jl")

const STYLES = [(; color = :gray45, marker = :circle), (; color = :orange, marker = :rect),
                (; color = :green, marker = :diamond), (; color = :purple, marker = :dtriangle),
                (; color = :blue, marker = :xcross)]

function build_figure()
    m = TwoPeriodModel(; r₁ = RULES_SHOCK)
    unit = 100 / loss(m, discretion(m))      # losses in percent of the loss under discretion
    policies = [(name, rule_equilibrium(rule, m), style)
                for ((name, rule), style) in zip(compared_rules(m), STYLES)]
    # Last, so that it is visible on top of the rule that nearly coincides with it.
    push!(policies, ("Commitment", commitment(m), (; color = :red, marker = :utriangle)))

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 520))
    axis(row, column, title, ylabel) = Axis(fig[row, column]; title, ylabel, xticks = 0:3, xlabel = "Period")
    rate = axis(1, 1, "Policy Rate", "Percent per year")
    gap = axis(1, 2, "Output Gap", "Percent")
    inflation = axis(2, 1, "Inflation", "Percent per year")
    curve = Axis(fig[2, 2]; title = "Loss", xlabel = L"Interest rate in period 2, $i_2$ (percent per year)",
                 ylabel = "Percent of discretion loss")

    foreach(ax -> hlines!(ax, 0; color = :black, linewidth = 0.6), (rate, gap, inflation))
    rates = range(0, m.ρ + 0.0005; length = 200)
    lines!(curve, 400 * rates, [unit * loss(m, outcome(m, 0.0, i₂)) for i₂ in rates]; color = :black)
    for (label, s, (; color, marker)) in policies
        # Commitment has a dashed line and hollow markers.
        optimal = label == "Commitment"
        fill = optimal ? :transparent : color
        markers = (; marker, markersize = optimal ? 13 : 9, strokecolor = color, strokewidth = optimal ? 1.3 : 0)
        style = (; color, linestyle = optimal ? :dash : :solid, markercolor = fill, markers..., label)
        # The steady state before the shock (period 0) and after it (period 3).
        scatterlines!(rate, 0:3, 400 * [m.ρ; s.i; m.ρ]; style...)
        scatterlines!(gap, 0:3, 100 * [0; s.x; 0]; style...)
        scatterlines!(inflation, 0:3, 400 * [0; s.π; 0]; style...)
        scatter!(curve, 400 * s.i[2], unit * loss(m, s); color = fill, markers...)
    end
    ylims!(curve, 0, 110)
    Legend(fig[3, 1:2], rate; orientation = :horizontal, nbanks = 2, framevisible = false)
    return fig
end
