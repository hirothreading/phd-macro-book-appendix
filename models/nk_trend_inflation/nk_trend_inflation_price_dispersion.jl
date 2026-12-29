# Reset price inflation and price dispersion in the steady state of the Calvo model, for
# steady-state inflation between -2 and 2 percent per quarter. Used in the chapter on the New
# Keynesian model.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    inflation = range(-0.02, 0.02; length = 401)
    steady = steady_state.(inflation, Ref(CalvoParameters()))
    xlabel = L"Steady-state inflation, $\bar{\pi}$ (percent per quarter)"

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 300))
    left = Axis(fig[1, 1]; title = "Reset Price Inflation", xlabel, ylabel = "Percent per quarter")
    lines!(left, 100 * inflation, 100 * getfield.(steady, :reset_inflation); color = :blue,
           label = L"\bar{\pi}^{\#}")
    lines!(left, 100 * inflation, 100 * inflation; color = :black, linestyle = :dash,
           label = L"\bar{\pi}")
    axislegend(left; position = :lt)

    right = Axis(fig[1, 2]; title = "Price Dispersion", xlabel, ylabel = L"\bar{v}^{p}",
                 yticks = 1:0.02:1.1)
    lines!(right, 100 * inflation, getfield.(steady, :dispersion); color = :blue)
    return fig
end
