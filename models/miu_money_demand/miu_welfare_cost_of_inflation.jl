# The money demand curve and the consumer surplus lost at a nominal interest rate of i* = 40
# percent: revenue from the inflation tax to the left of m(i*), and the deadweight loss to
# its right. Used in the chapter on the monetary DSGE model.

using BookCode, CairoMakie

include("model.jl")

const I_STAR = 0.4      # the nominal interest rate i*, chosen for the illustration

function build_figure()
    p = MoneyDemandParameters()
    m_star = money_demand(I_STAR, p)
    lowest, highest = 0.5, 1.4      # real money balances for which the curve is drawn
    curve = range(lowest, highest; length = 400)
    loss = range(m_star, highest; length = 300)
    percent(m) = 100 * interest_rate(m, p)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "Real money balances",
              ylabel = "Nominal interest rate (percent)", xticks = 0:0.2:highest,
              yticks = 0:20:200)
    band!(ax, [0, m_star], 0, 100 * I_STAR; color = :gray90, label = "Inflation tax revenue")
    band!(ax, loss, zeros(length(loss)), percent.(loss); color = :gray65, label = "Deadweight loss")
    lines!(ax, [0, m_star], fill(100 * I_STAR, 2); color = :black, linewidth = 1)
    lines!(ax, [m_star, m_star], [0, 100 * I_STAR]; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, curve, percent.(curve); color = :blue, label = "Money demand")
    text!(ax, 0.02, 100 * I_STAR; text = L"i^{*}", align = (:left, :bottom), offset = (0, 2), fontsize = 15)
    text!(ax, m_star, 0; text = L"m(i^{*})", align = (:right, :bottom), offset = (-4, 2), fontsize = 15)
    axislegend(ax; position = :rt)
    xlims!(ax, 0, highest)
    ylims!(ax, 0, 200)
    return fig
end
