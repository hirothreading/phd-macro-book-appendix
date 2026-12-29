# The federal funds rate, the 3-month Treasury bill rate and detrended US real GDP, quarterly,
# 1967Q1 to 2008Q2, with NBER recessions shaded. Detrended GDP is 100 times the log deviation
# from the two-sided HP trend (λ = 1600).
# Used in the chapter on the monetary DSGE model. Follows the sample of Walsh (2010), "Monetary
# Theory and Policy".
# Data: FRED series GDPC1 (Bureau of Economic Analysis), quarterly averages of the monthly
# series FEDFUNDS and TB3MS (Federal Reserve Board), and USREC.

using BookCode, CairoMakie, Dates

const SAMPLE = (first_date = Date(1967, 1, 1), last_date = Date(2008, 6, 30))

function build_figure()
    gdp = load_fred("GDPC1"; SAMPLE...)
    funds_rate = quarterly_average(load_fred("FEDFUNDS"; SAMPLE...))
    bill_rate = quarterly_average(load_fred("TB3MS"; SAMPLE...))

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent", xticks = 1970:5:2005)
    recession_bars!(ax, gdp.date, load_fred("USREC"))
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, decimal_year.(funds_rate.date), funds_rate.value; color = :blue, label = "Federal funds rate")
    lines!(ax, decimal_year.(bill_rate.date), bill_rate.value;
           color = :red, linestyle = :dash, label = "3-month Treasury bill rate")
    lines!(ax, decimal_year.(gdp.date), 100 * hp_filter(log.(gdp.value)).cycle;
           color = :black, label = "Real GDP, deviation from trend")
    axislegend(ax; position = :rt)
    return fig
end
