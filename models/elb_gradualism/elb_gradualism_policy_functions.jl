# The interest rate, the output gap, inflation and society's loss after a large fall in the efficient
# real rate, as functions of the interest rate before the shock, with and without a smoothing motive.
# Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    m = TwoPeriodGradualism()
    kink = highest_binding_initial_rate(m, SMOOTHING_WEIGHT, LARGE_SHOCK)
    initial_rates = sort([range(0, 0.02; length = 101); kink])
    solve(w) = [gradualism(m, w; i₀, r₁ = LARGE_SHOCK) for i₀ in initial_rates]
    without, with = solve(0.0), solve(SMOOTHING_WEIGHT)
    reference = social_loss(m, first(without))

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 500))
    panels = [("Interest Rate in Period 1", "Percent per year", s -> 400 * s.i₁),
              ("Output Gap in Period 1", "Percent", s -> 100 * s.x₁),
              ("Inflation in Period 1", "Percent per year", s -> 400 * s.π₁),
              ("Society's Loss", "Without smoothing = 100", s -> 100 * social_loss(m, s) / reference)]
    for (k, (title, ylabel, value)) in enumerate(panels)
        row, column = fldmod1(k, 2)
        ax = Axis(fig[row, column]; title, ylabel, xticks = 0:2:8,
                  xlabel = row == 2 ? L"Initial interest rate, $i_0$ (percent per year)" : "")
        xlims!(ax, 0, 8)
        k == 4 && ylims!(ax, 0, 110)
        vlines!(ax, 400 * m.ρ; color = :gray60, linestyle = :dot, linewidth = 1)
        lines!(ax, 400 * initial_rates, value.(without); color = :blue, linestyle = :dash, label = "Without smoothing")
        lines!(ax, 400 * initial_rates, value.(with); color = :black, label = "With smoothing")
        k == 1 && Legend(fig[3, 1:2], ax; orientation = :horizontal, framevisible = false)
    end
    return fig
end
