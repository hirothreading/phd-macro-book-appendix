# The choice of the interest rate of period 2 under commitment in the two-period model, when the
# interest rate of period 1 is at zero: the loss, and the marginal cost and benefit of a lower rate.
# Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    m = TwoPeriodModel()
    rates = range(0, m.ρ + 0.001; length = 200)
    unit = 100 / loss(m, discretion(m))      # losses in percent of the loss under discretion
    by_period = [unit * period_losses(m, outcome(m, 0.0, i₂)) for i₂ in rates]
    margins = [promise_costs_and_benefits(m, i₂) for i₂ in rates]
    chosen = commitment(m).i[2]

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 370))
    xlabel = L"Interest rate in period 2, $i_2$ (percent per year)"
    left = Axis(fig[1, 1]; title = "Loss", xlabel, ylabel = "Percent of discretion loss")
    right = Axis(fig[1, 2]; title = "Marginal Cost and Benefit of a Lower Rate", xlabel,
                 ylabel = "Percent of discretion loss, per point")
    for ax in (left, right)
        vlines!(ax, 400 * chosen; color = :gray60, linestyle = :dash, linewidth = 1)
        vlines!(ax, 400 * m.ρ; color = :gray60, linestyle = :dot, linewidth = 1)
        xlims!(ax, 0, 400 * last(rates))
    end
    lines!(left, 400 * rates, first.(by_period); color = :blue, linestyle = :dash, label = "Period 1")
    lines!(left, 400 * rates, last.(by_period); color = :red, linestyle = :dash, label = "Period 2")
    lines!(left, 400 * rates, sum.(by_period); color = :black, linewidth = 2, label = "Total")
    scatter!(left, 400 * [chosen, m.ρ], unit * [loss(m, commitment(m)), loss(m, discretion(m))];
             color = :black, markersize = 9)
    # One percentage point a year is 1/400 a quarter.
    lines!(right, 400 * rates, unit / 400 * getfield.(margins, :cost); color = :red, label = "Marginal cost")
    lines!(right, 400 * rates, unit / 400 * getfield.(margins, :benefit); color = :blue, label = "Marginal benefit")
    scatter!(right, 400 * chosen, unit / 400 * promise_costs_and_benefits(m, chosen).cost;
             color = :black, markersize = 9)
    ylims!(left, 0, 115)
    foreach(ax -> axislegend(ax; position = :ct, framevisible = false), (left, right))
    return fig
end
