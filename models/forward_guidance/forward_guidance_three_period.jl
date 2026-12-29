# Optimal policy in the model of three periods, without and with discounting: the paths, and the
# marginal benefit and cost of a lower interest rate in period 3.
# Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

const LOW_RATE = -0.04        # the natural real rate in period 1, per quarter
const CASES = [
    (model = DiscountingModel(), color = :blue, label = "Commitment, no discounting"),
    (model = DiscountingModel(α₁ = 0.5, α₂ = 0.5), color = :red,
     label = L"Commitment, $\alpha_1=\alpha_2=0.5$")]
const VARIABLES = [(name = :i, title = "Interest Rate", scale = 400, unit = "Percent per year"),
                   (name = :x, title = "Output Gap", scale = 100, unit = "Percent"),
                   (name = :π, title = "Inflation", scale = 400, unit = "Percent per year")]

function build_figure()
    ρ = steady_state_rate(DiscountingModel())
    r = [LOW_RATE, ρ, ρ]

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 540))
    without_commitment = discretion(DiscountingModel(), r)      # the same with discounting
    for (panel, (; name, title, scale, unit)) in enumerate(VARIABLES)
        ax = Axis(fig[fldmod1(panel, 2)...]; title, ylabel = unit, xlabel = "Period", xticks = 1:3)
        name == :i || hlines!(ax, 0; color = :black, linestyle = :dot, linewidth = 1)
        scatterlines!(ax, 1:3, scale * without_commitment[name]; color = :gray50, linestyle = :dash,
                      marker = :rect, markersize = 7, label = "Discretion")
        for (; model, color, label) in CASES
            scatterlines!(ax, 1:3, scale * commitment(model, r)[name]; color, markersize = 8, label)
        end
        panel == 1 && Legend(fig[4, 1:2], ax; orientation = :horizontal, framevisible = false)
    end

    # The loss is in squared percentage points (inflation per quarter) and the rate in percent a year.
    ax = Axis(fig[2, 2]; title = "A Lower Rate in Period 3", ylabel = "Change in the loss",
              xlabel = L"Interest rate in period 3, $i_3$ (percent per year)")
    rates = range(0, 4; length = 101)
    for (; model, color) in CASES
        tradeoff = [later_rate_tradeoff(model, r, i₃ / 400) for i₃ in rates]
        lines!(ax, rates, 100^2 / 400 * [t.benefit for t in tradeoff]; color)
        lines!(ax, rates, 100^2 / 400 * [t.cost for t in tradeoff]; color, linestyle = :dash)
        vlines!(ax, 400 * commitment(model, r).i[3]; color, linestyle = :dot, linewidth = 1)
    end
    styles = [LineElement(color = :black, linestyle = s) for s in (:solid, :dash)]
    # Below the panel, where it covers no line
    Legend(fig[3, 2], styles, ["Benefit in period 1", "Cost in periods 2 and 3"]; orientation = :horizontal,
           framevisible = false)
    ylims!(ax, -0.09, 0.08)
    return fig
end
