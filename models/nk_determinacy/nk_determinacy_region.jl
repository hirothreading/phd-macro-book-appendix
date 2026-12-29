# The responses to inflation and the output gap in a Taylor-type rule for which the New
# Keynesian model has a unique stable equilibrium. Used in the chapter on determinacy.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    ϕ_y = [0, 2]
    boundary = smallest_inflation_response.(ϕ_y, Ref(DeterminacyParameters()))

    set_theme!(textbook_theme())
    fig = Figure(; size = (500, 400))
    ax = Axis(fig[1, 1]; xlabel = L"\phi_y", ylabel = L"\phi_{\pi}", xlabelsize = 16,
              ylabelsize = 16, xticks = 0:0.5:2, yticks = 0:0.5:2)
    band!(ax, ϕ_y, [0, 0], boundary; color = :gray85)
    lines!(ax, ϕ_y, boundary; color = :black)
    text!(ax, 1, 1.5; text = "Determinacy", align = (:center, :center), fontsize = 14)
    text!(ax, 1, 0.5; text = "Indeterminacy", align = (:center, :center), fontsize = 14)
    limits!(ax, 0, 2, 0, 2)
    return fig
end
