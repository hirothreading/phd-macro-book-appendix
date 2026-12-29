# Aggregate demand and supply in the low state of the New Keynesian model, for a persistence of the
# low state below and above the threshold at which θ = 1. The normal state is absorbing and has zero
# inflation. Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

const PANELS = [(p = 0.5, title = L"$p=0.5$, $\theta=2.9$"), (p = 0.8, title = L"$p=0.8$, $\theta=0.3$")]
const REAL_RATES = [(r_L = 0.03 / 4, linestyle = :solid), (r_L = -0.04 / 4, linestyle = :dash)]

function build_figure()
    m = NewKeynesianModel()
    kink = -steady_state_rate(m) / m.ϕ_π
    inflation = [range(-0.03, kink; length = 2); 0.01]     # demand is linear on each side of the kink

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 370))
    for (column, (; p, title)) in enumerate(PANELS)
        # Demand at the bound is steeper than supply on the left (θ > 1) and flatter on the right.
        ax = Axis(fig[1, column]; title, titlefont = :regular, xlabel = L"Output gap, $x_L$ (percent)",
                  ylabel = column == 1 ? L"Inflation, $\pi_L$ (percent per year)" : "",
                  xticks = -10:2:2, yticks = -8:2:2)
        limits!(ax, -10, 3, -9, 2)
        hlines!(ax, 400 * kink; color = :gray60, linestyle = :dot, linewidth = 1)
        lines!(ax, 100 * supply.(Ref(m), p, inflation), 400 * inflation; color = :red, label = "Supply")
        for (; r_L, linestyle) in REAL_RATES
            label = "Demand, real rate of $(round(Int, 400 * r_L)) percent"
            lines!(ax, 100 * demand.(Ref(m), p, r_L, inflation), 400 * inflation; color = :blue, linestyle,
                   label = replace(label, "-" => "−"))
            # The solutions with the regime PIR in the normal state.
            for s in msv_solutions(m, transition_matrix(p, 1), [r_L, steady_state_rate(m)])
                endswith(s.regimes, "PIR)") || continue
                scatter!(ax, 100 * s.x[1], 400 * s.π[1]; color = :black, markersize = 9)
            end
        end
        column == 1 && Legend(fig[2, 1:2], ax; orientation = :horizontal, framevisible = false)
    end
    return fig
end
