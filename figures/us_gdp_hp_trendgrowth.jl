# Trend growth of US real GDP per worker, 1950Q2 to 2024Q4, with NBER recessions shaded. The
# trend is the two-sided HP trend (λ = 1600) of the log of real GDP per worker, and growth is
# 400 times its quarterly change, so percent per year. Workers are civilian employment aged
# 16 and over in the household survey, averaged over the months of each quarter.
# Used in the introduction. Data: FRED series GDPC1 (Bureau of Economic Analysis), CE16OV (Bureau
# of Labor Statistics) and USREC.

using BookCode, CairoMakie, DataFrames, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    gdp = load_fred(:gdp => "GDPC1"; first_date = FIRST_DATE, last_date = LAST_DATE)
    employment = load_fred("CE16OV"; first_date = FIRST_DATE, last_date = LAST_DATE)
    workers = rename(quarterly_average(employment), :value => :workers)
    data = innerjoin(gdp, workers; on = :date)

    trend = hp_filter(log.(data.gdp ./ data.workers)).trend
    growth = 400 * diff(trend)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent per year", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, decimal_year.(data.date[2:end]), growth; color = :blue)
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    return fig
end
