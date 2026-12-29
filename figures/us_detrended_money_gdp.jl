# US real GDP, M1 and M2 as deviations from trend, quarterly, 1967Q1 to 2008Q2, with NBER
# recessions shaded. The deviations are 100 times the log deviation from the two-sided HP
# trend (λ = 1600).
# Used in the chapter on the monetary DSGE model. Follows the sample of Walsh (2010), "Monetary
# Theory and Policy".
# Data: FRED series GDPC1 (Bureau of Economic Analysis), quarterly averages of the monthly
# series M1SL and M2SL (Federal Reserve Board), and USREC.

using BookCode, CairoMakie, Dates

const SAMPLE = (first_date = Date(1967, 1, 1), last_date = Date(2008, 6, 30))

percent_from_trend(series) = 100 * hp_filter(log.(series.value)).cycle

function build_figure()
    gdp = load_fred("GDPC1"; SAMPLE...)
    m1 = quarterly_average(load_fred("M1SL"; SAMPLE...))
    m2 = quarterly_average(load_fred("M2SL"; SAMPLE...))

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent deviation from trend", xticks = 1970:5:2005)
    recession_bars!(ax, gdp.date, load_fred("USREC"))
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, decimal_year.(gdp.date), percent_from_trend(gdp); color = :black, label = "Real GDP")
    lines!(ax, decimal_year.(m1.date), percent_from_trend(m1); color = :blue, linestyle = :dash, label = "M1")
    lines!(ax, decimal_year.(m2.date), percent_from_trend(m2); color = :red, label = "M2")
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
