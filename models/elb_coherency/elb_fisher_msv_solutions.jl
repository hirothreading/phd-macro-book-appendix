# Inflation in the low state in each MSV solution of the Fisherian model, against the real rate in
# that state. The normal state is absorbing. Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

const PERSISTENCE = 0.8
const LOWEST_RATE = 1.0     # left end of the horizontal axis, percent per year

function build_figure()
    m = FisherianModel()
    annual_percent = 400
    ρ = steady_state_rate(m)
    threshold(normal) = lowest_real_rate(m, PERSISTENCE, normal)

    set_theme!(textbook_theme())
    fig = Figure(; size = (600, 400))
    ax = Axis(fig[1, 1]; xlabel = L"Real interest rate in the low state, $r_L$ (percent per year)",
              ylabel = L"Inflation in the low state, $\pi_L$ (percent per year)", xticks = 1:4,
              yticks = -5:0)
    limits!(ax, LOWEST_RATE, annual_percent * ρ, -5.6, 0.9)

    # The number of solutions, from none on the left to four on the right.
    edges = annual_percent * [threshold("PIR"), threshold("ZIR")]
    vlines!(ax, edges; color = :gray60, linestyle = :dot, linewidth = 1)
    middles = ([LOWEST_RATE; edges] + [edges; annual_percent * ρ]) / 2
    for (x, words) in zip(middles, ["No solution", "Two solutions", "Four solutions"])
        text!(ax, x, 0.5; text = words, align = (:center, :center), fontsize = 12)
    end

    for (normal, color) in (("PIR", :blue), ("ZIR", :red)), (low, linestyle) in (("PIR", :solid), ("ZIR", :dash))
        r_L = [threshold(normal), ρ]
        π_L = low_state_inflation.(Ref(m), PERSISTENCE, r_L, low, normal)
        lines!(ax, annual_percent * r_L, annual_percent * π_L; color, linestyle, label = "($low, $normal)")
    end
    # The interest rate that the rule asks for is zero on this line.
    hlines!(ax, -annual_percent * ρ / m.ϕ_π; color = :black, linewidth = 0.6)
    text!(ax, LOWEST_RATE + 0.05, -annual_percent * ρ / m.ϕ_π; text = L"\pi_L=-\rho/\phi_\pi",
          align = (:left, :bottom), fontsize = 13)
    axislegend(ax; position = :lb, framevisible = false, patchsize = (30, 10), rowgap = 0)
    return fig
end
