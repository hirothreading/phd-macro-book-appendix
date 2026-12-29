# The paths of the interest rate, the output gap and inflation after a large fall in the efficient
# real rate, under discretion with and without a smoothing motive and under commitment, and society's
# loss as a function of the smoothing weight. Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    m = TwoPeriodGradualism()
    i₀, r₁ = m.ρ, LARGE_SHOCK
    policies = [
        (s = gradualism(m, 0.0; i₀, r₁), label = "Without smoothing", color = :blue, marker = :circle),
        (s = gradualism(m, SMOOTHING_WEIGHT; i₀, r₁), label = "With smoothing", color = :black, marker = :rect),
        (s = commitment_outcome(m, r₁), label = "Commitment", color = :red, marker = :xcross),
    ]
    panels = [("Interest Rate", "Percent per year", s -> 400 * [i₀, s.i₁, s.i₂]),
              ("Output Gap", "Percent", s -> 100 * [0, s.x₁, s.x₂]),
              ("Inflation", "Percent per year", s -> 400 * [0, s.π₁, s.π₂])]

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 500))
    for (k, (title, ylabel, path)) in enumerate(panels)
        row, column = fldmod1(k, 2)
        ax = Axis(fig[row, column]; title, ylabel, xlabel = "Period", xticks = 0:2)
        hlines!(ax, k == 1 ? 400 * m.ρ : 0; color = :gray60, linestyle = :dot, linewidth = 1)
        for (; s, label, color, marker) in policies
            scatterlines!(ax, 0:2, path(s); color, marker, label, markersize = 9,
                          markercolor = marker == :circle ? :white : color, strokecolor = color,
                          strokewidth = marker == :circle ? 1.2 : 0)
        end
        k == 1 && Legend(fig[3, 1:2], ax; orientation = :horizontal, framevisible = false)
    end

    weights = range(0, 0.25; length = 501)
    reference = social_loss(m, policies[1].s)
    relative_loss(s) = 100 * social_loss(m, s) / reference
    ax = Axis(fig[2, 2]; title = "Society's Loss", ylabel = "Without smoothing = 100",
              xlabel = L"Smoothing weight, $\vartheta_{\Delta i}$", xticks = 0:0.05:0.25)
    limits!(ax, 0, 0.25, 0, 140)
    hlines!(ax, 100; color = :blue, linestyle = :dash)
    hlines!(ax, relative_loss(policies[3].s); color = :red, linestyle = :dash)
    lines!(ax, weights, [relative_loss(gradualism(m, w; i₀, r₁)) for w in weights]; color = :black)
    scatter!(ax, SMOOTHING_WEIGHT, relative_loss(policies[2].s); color = :black, marker = :rect, markersize = 9)
    return fig
end
