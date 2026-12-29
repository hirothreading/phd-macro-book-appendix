# An announced cut in the interest rate, without discounting and with two degrees of discounting: the
# paths when the cut comes in period 10, and the effect in period 1 by the period of the cut.
# Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

const CUT = 0.01 / 4          # one percentage point a year, for one quarter
const CASES = [
    (model = DiscountingModel(), color = :blue, linestyle = :solid, label = "No discounting"),
    (model = DiscountingModel(α₁ = 0.15, α₂ = 0.20), color = :gray40, linestyle = :dash,
     label = L"$\alpha_1=0.15$, $\alpha_2=0.20$"),
    (model = DiscountingModel(α₁ = 0.5, α₂ = 0.5), color = :red, linestyle = :solid,
     label = L"$\alpha_1=\alpha_2=0.5$")]
const VARIABLES = [(name = :x, title = "Output Gap", scale = 100, unit = "Percent"),
                   (name = :π, title = "Inflation", scale = 400, unit = "Percent per year")]

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 540))
    for (column, (; name, title, scale, unit)) in enumerate(VARIABLES)
        # The paths for a cut in period 10.
        ax = Axis(fig[1, column]; title = "$title, Cut in Period 10", ylabel = unit, xlabel = "Period",
                  xticks = 1:2:13)
        hlines!(ax, 0; color = :black, linestyle = :dot, linewidth = 1)
        for (; model, color, linestyle, label) in CASES
            path = announced_cut(model, 10; cut = CUT, periods = 13)[name]
            scatterlines!(ax, 1:13, scale * path; color, linestyle, markersize = 6, label)
        end
        column == 1 && Legend(fig[3, 1:2], ax; orientation = :horizontal, framevisible = false)
        # The effect in period 1. On a logarithmic scale constant growth is a straight line.
        ax = Axis(fig[2, column]; title = "$title in Period 1", ylabel = "$unit (log scale)",
                  xlabel = L"Period of the cut, $k$", yscale = log10, xticks = [1; 5:5:20],
                  yticks = ([0.01, 0.1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"]))
        for (; model, color, linestyle) in CASES
            effect = [response(model, k - 1; cut = CUT)[name] for k in 1:20]
            scatterlines!(ax, 1:20, scale * effect; color, linestyle, markersize = 6)
        end
    end
    return fig
end
