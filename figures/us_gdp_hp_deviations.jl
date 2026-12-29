# Deviations of US real GDP from two trends, quarterly, 1950Q1 to 2024Q4, with NBER
# recessions shaded: the two-sided HP trend of log real GDP (λ = 1600) and the log-linear
# trend. Both deviations are 100 times the log deviation.
# Used in the introduction. Data: FRED series GDPC1 (Bureau of Economic Analysis) and USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    data = load_fred(:gdp => "GDPC1"; first_date = FIRST_DATE, last_date = LAST_DATE)
    hp_cycle = hp_filter(log.(data.gdp)).cycle
    loglinear_cycle = loglinear_trend(data.gdp).cycle
    years = decimal_year.(data.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent deviation from trend", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, years, 100 * hp_cycle; color = :red, label = "HP filter")
    lines!(ax, years, 100 * loglinear_cycle; color = :blue, label = "Log-linear trend")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    axislegend(ax; position = :lt)
    return fig
end
