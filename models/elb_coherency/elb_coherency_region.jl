# The responses to inflation and the transition probabilities for which there is exactly one MSV
# solution for every value of the real rate: the same-sign condition. Used in the chapter on the
# effective lower bound.

using BookCode, CairoMakie

include("model.jl")

"Two probabilities p and q with p + q - 1 = λ. The condition is the same for every such pair."
probabilities(λ) = (p = (1 + λ) / 2, q = (1 + λ) / 2)

function build_figure()
    models = ["Fisherian model" => ϕ_π -> FisherianModel(; ϕ_π),
              "New Keynesian model" => ϕ_π -> NewKeynesianModel(; ϕ_π)]
    λ_grid, ϕ_grid = range(-0.999, 0.999; length = 500), range(0.0011, 1.999; length = 500)

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 370))
    for (column, (title, model)) in enumerate(models)
        ax = Axis(fig[1, column]; title, titlefont = :regular, xlabel = L"Autocorrelation of the real rate, $p+q-1$",
                  ylabel = column == 1 ? L"\phi_\pi" : "", ylabelsize = 16, xticks = -1:0.5:1, yticks = 0:0.5:2)
        holds = [same_sign(model(ϕ_π), transition_matrix(probabilities(λ)...)) for λ in λ_grid, ϕ_π in ϕ_grid]
        heatmap!(ax, λ_grid, ϕ_grid, holds; colormap = [:white, :gray85], colorrange = (0, 1), rasterize = 4)
        # The boundary in closed form.
        bound = passive_rule_bound.(Ref(model(1.0)), λ_grid)
        positive = bound .> 0
        first_λ = λ_grid[findfirst(positive)]
        lines!(ax, λ_grid[positive], bound[positive]; color = :black)
        lines!(ax, [first_λ, first_λ], [0, 1]; color = :black)
        lines!(ax, [-1, 1], [1, 1]; color = :black)
        text!(ax, 0, 1.5; text = "Active rule: the condition never holds", align = (:center, :center), fontsize = 12)
        text!(ax, column == 1 ? -0.5 : -0.2, 0.5; text = "One solution for\nevery real rate",
              align = (:center, :center), justification = :center, fontsize = 12)
        limits!(ax, -1, 1, 0, 2)
    end
    return fig
end
