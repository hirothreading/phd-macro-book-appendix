# The actual US real interest rate and the two-sided Laubach-Williams estimate of the natural
# rate, quarterly, 1961Q1 to 2026Q3, in percent a year. The actual rate is the one that the
# model uses: the federal funds rate (before 1965, the discount rate) less expected inflation.
# Used in the chapter on the New Keynesian model. Data: Federal Reserve Bank of New York,
# data/other/laubach_williams.csv.

include("laubach_williams.jl")

function build_figure()
    estimates = load_laubach_williams()
    years = decimal_year.(estimates.date)
    real_rate = estimates.policy_rate - estimates.expected_inflation

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent", xticks = 1960:10:2020)
    lines!(ax, years, real_rate; color = :blue, label = "Actual real federal funds rate")
    lines!(ax, years, estimates.rstar_two_sided;
           color = :red, label = "Natural rate (two-sided estimate)")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    axislegend(ax; position = :rt)
    return fig
end
