# Examples of the normal, gamma and beta densities, three families of priors for the
# parameters of a DSGE model. Used in the chapter on the New Keynesian model.

using BookCode, CairoMakie

include("model.jl")

const COLORS = [:blue, :red, :green, :orange, :purple]

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 340))

    normal = Axis(fig[1, 1]; title = "Normal", xlabel = L"x", ylabel = "Density")
    x = range(-5, 5; length = 400)
    for ((μ, σ²), color) in zip([(0, 0.2), (0, 1), (0, 5), (-2, 0.5)], COLORS)
        lines!(normal, x, normal_density.(x; μ, σ²); color, label = L"\mu = %$μ,\; \sigma^2 = %$σ²")
    end

    gamma = Axis(fig[1, 2]; title = "Gamma", xlabel = L"x")
    x = range(0, 20; length = 400)
    for ((k, θ), color) in zip([(1, 2), (2, 2), (3, 2), (5, 1), (9, 0.5)], COLORS)
        lines!(gamma, x, gamma_density.(x; k, θ); color, label = L"k = %$k,\; \theta = %$θ")
    end

    beta = Axis(fig[1, 3]; title = "Beta", xlabel = L"x")
    x = range(0.001, 0.999; length = 999)       # some of the densities are infinite at 0 or 1
    for ((α, β), color) in zip([(0.5, 0.5), (5, 1), (1, 3), (2, 2), (2, 5)], COLORS)
        lines!(beta, x, beta_density.(x; α, β); color, label = L"\alpha = %$α,\; \beta = %$β")
    end
    ylims!(beta, 0, 3)

    for (column, ax) in enumerate([normal, gamma, beta])
        Legend(fig[2, column], ax; framevisible = false, rowgap = 0, padding = 0, tellwidth = false,
               valign = :top)
    end
    rowgap!(fig.layout, 8)
    rowsize!(fig.layout, 2, 105)       # the height of the longest legend
    return fig
end
