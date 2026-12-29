# The strength of unconventional policy and the response to inflation for which there is exactly one
# MSV solution for every value of the real rate, for two degrees of persistence of the low state.
# Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    α_grid, ϕ_grid = range(0, 1; length = 500), range(0.005, 3.995; length = 800)
    model(α_u, ϕ_π) = UnconventionalPolicyModel(; conventional = NewKeynesianModel(; ϕ_π), α_u)

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 370))
    for (column, p) in enumerate((0.5, 0.8))
        ax = Axis(fig[1, column]; title = L"p=%$p", xlabel = L"Weight of the notional rate, $\alpha_u$",
                  ylabel = column == 1 ? L"\phi_\pi" : "", ylabelsize = 16, xticks = (0:0.25:1, ["0", "0.25", "0.5", "0.75", "1"]), yticks = 0:4)
        P = transition_matrix(p, 1)
        holds = [same_sign(model(α_u, ϕ_π), P) for α_u in α_grid, ϕ_π in ϕ_grid]
        heatmap!(ax, α_grid, ϕ_grid, holds; colormap = [:white, :gray85], colorrange = (0, 1), rasterize = 4)
        # The boundaries in closed form.
        curve(level, from, to) = (a = range(from, to; length = 200); lines!(ax, a, level ./ a; color = :black))
        curve(1.0, 0.25, 1.0)
        lines!(ax, [0, 1], [1, 1]; color = :black)
        bound = passive_rule_bound(NewKeynesianModel(), p)
        if bound > 0
            lines!(ax, [0, 1], [bound, bound]; color = :black)
            curve(bound, bound, 1.0)
        end
        hlines!(ax, 1.5; color = :black, linestyle = :dot, linewidth = 1)
        scatter!(ax, 2 / 3, 1.5; color = :black)
        text!(ax, 0.72, 2.7; text = "One solution for\nevery real rate", align = (:center, :center), justification = :center, fontsize = 12)
        text!(ax, 0.22, 2.0; text = "Active rule:\nnone or several", align = (:center, :center), justification = :center, fontsize = 12)
        limits!(ax, 0, 1, 0, 4)
    end
    return fig
end
