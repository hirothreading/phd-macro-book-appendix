# The government spending multiplier against the persistence of the low state: at the bound in the
# trap driven by fundamentals and in the one driven by confidence, and away from the bound. Used in
# the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

const CALIBRATIONS = [(model = FiscalPolicyModel(), title = L"Baseline: $\sigma=1$, $\kappa=0.172$"),
                      (model = flatter_model(), title = L"Flatter: $\sigma=2$, $\kappa=0.02$")]
const LOWEST_PERSISTENCE = 0.4     # left end of the horizontal axis

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 370))
    for (column, (; model, title)) in enumerate(CALIBRATIONS)
        ax = Axis(fig[1, column]; title, titlefont = :regular, xlabel = L"Persistence of the low state, $p$",
                  ylabel = column == 1 ? L"Spending multiplier, $dY_L/dG_L$" : "", xticks = 0.4:0.1:1, yticks = -4:2:6)
        limits!(ax, LOWEST_PERSISTENCE, 1, -4, 6)
        pole = persistence_threshold(model.nk)      # θ = 1
        vlines!(ax, pole; color = :gray60, linestyle = :dot, linewidth = 1)
        hlines!(ax, 1; color = :black, linewidth = 0.6)
        hlines!(ax, 0; color = :gray60, linewidth = 0.6)

        # The curves leave the axis limits well before they reach the pole.
        fundamentals, confidence = range(LOWEST_PERSISTENCE, pole - 1e-4; length = 1000), range(pole + 1e-4, 0.999; length = 1000)
        lines!(ax, fundamentals, multiplier_at_bound.(Ref(model), fundamentals); color = :blue,
               label = "At the bound, driven by fundamentals")
        lines!(ax, confidence, multiplier_at_bound.(Ref(model), confidence); color = :red, linestyle = :dash,
               label = "At the bound, driven by confidence")
        everywhere = range(LOWEST_PERSISTENCE, 0.999; length = 500)
        lines!(ax, everywhere, multiplier_away_from_bound.(Ref(model), everywhere); color = :black,
               linestyle = :dashdot, label = "Away from the bound")
        text!(ax, pole - 0.015, -3.8; text = L"\theta=1", align = (:right, :bottom), fontsize = 13)
        column == 1 && Legend(fig[2, 1:2], ax; orientation = :horizontal, framevisible = false)
    end
    return fig
end
