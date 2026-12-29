# Real marginal cost and the price markup in the steady state of the Calvo model, for
# steady-state inflation between -2 and 2 percent per quarter. The dashed lines are the values
# under flexible prices, (ϵ-1)/ϵ and ϵ/(ϵ-1). Used in the chapter on the New Keynesian model.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    p = CalvoParameters()
    inflation = range(-0.02, 0.02; length = 401)
    steady = steady_state.(inflation, Ref(p))
    flexible_markup = p.ϵ / (p.ϵ - 1)
    xlabel = L"Steady-state inflation, $\bar{\pi}$ (percent per quarter)"

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 300))
    left = Axis(fig[1, 1]; title = "Real Marginal Cost", xlabel, ylabel = L"\overline{mc}")
    hlines!(left, 1 / flexible_markup; color = :black, linestyle = :dash, linewidth = 1,
            label = "Flexible prices")
    lines!(left, 100 * inflation, getfield.(steady, :marginal_cost); color = :blue,
           label = "Sticky prices")
    axislegend(left; position = :lb)

    right = Axis(fig[1, 2]; title = "Price Markup", xlabel, ylabel = L"1/\overline{mc}")
    hlines!(right, flexible_markup; color = :black, linestyle = :dash, linewidth = 1)
    lines!(right, 100 * inflation, getfield.(steady, :markup); color = :blue)
    return fig
end
