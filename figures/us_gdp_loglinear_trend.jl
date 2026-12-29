# The log of US real GDP and its log-linear trend, quarterly, 1950Q1 to 2024Q4, with NBER
# recessions shaded. The trend is the least-squares line through log real GDP over this sample.
# Used in the introduction. Data: FRED series GDPC1 (Bureau of Economic Analysis) and USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    data = load_fred(:gdp => "GDPC1"; first_date = FIRST_DATE, last_date = LAST_DATE)
    trend = loglinear_trend(data.gdp).trend
    years = decimal_year.(data.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Log of real GDP", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, years, log.(data.gdp); color = :blue, label = "Log real GDP")
    lines!(ax, years, trend; color = :red, linestyle = :dash, label = "Log-linear trend")
    axislegend(ax; position = :rb)
    return fig
end
