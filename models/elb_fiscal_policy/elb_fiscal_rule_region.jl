# How many MSV solutions there are when government spending follows the growth rule, against the
# persistence of the low state and the response of spending growth to inflation. Used in the chapter
# on the effective lower bound.

using BookCode, CairoMakie

include("fiscal_rule.jl")

const CALIBRATIONS = [(policy = FiscalPolicyModel(), title = L"Baseline: $\sigma=1$, $\kappa=0.172$"),
                      (policy = flatter_model(), title = L"Flatter: $\sigma=2$, $\kappa=0.02$")]

function build_figure()
    p_grid = range(0.3, 0.9999; length = 600)
    highest = 1.8          # top of the vertical axis

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 370))
    for (column, (; policy, title)) in enumerate(CALIBRATIONS)
        ax = Axis(fig[1, column]; title, titlefont = :regular, xlabel = L"Persistence of the low state, $p$",
                  ylabel = column == 1 ? L"Response of spending growth to inflation, $\psi_\pi$" : "",
                  xticks = 0.4:0.2:1, yticks = 0:0.5:1.5)
        unique_above = required_response(policy, 1.0)
        exists_above = required_response.(Ref(policy), persistence_with_sticky_prices.(Ref(policy), p_grid))
        band!(ax, p_grid, fill(unique_above, length(p_grid)), fill(highest, length(p_grid)); color = :gray75)
        band!(ax, p_grid, max.(exists_above, 0), fill(unique_above, length(p_grid)); color = :gray92)
        hlines!(ax, unique_above; color = :black)
        lines!(ax, p_grid, exists_above; color = :black)
        text!(ax, 0.6, (unique_above + highest) / 2; text = "Exactly one solution", align = (:center, :center), fontsize = 12)
        text!(ax, 0.55, 0.5 * unique_above; text = "Two solutions\nfor every shock", align = (:center, :center),
              justification = :center, fontsize = 12)
        text!(ax, column == 1 ? 0.9 : 0.8, column == 1 ? 0.25 : 0.12; text = "Four, two,\nor none",
              align = (:center, :center), justification = :center, fontsize = 12)
        column == 2 && lines!(ax, [0.865, 0.945], [0.12, 0.12]; color = :black, linewidth = 0.8)    # points into the area
        limits!(ax, 0.3, 1, 0, highest)
    end
    return fig
end
