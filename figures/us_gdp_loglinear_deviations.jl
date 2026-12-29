# Deviations of US real GDP from its log-linear trend (100 times the log deviation),
# quarterly, 1950Q1 to 2024Q4, with NBER recessions shaded.
# Used in the introduction. Data: FRED series GDPC1 (Bureau of Economic Analysis) and USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    data = load_fred(:gdp => "GDPC1"; first_date = FIRST_DATE, last_date = LAST_DATE)
    cycle = loglinear_trend(data.gdp).cycle

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent deviation from trend", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, decimal_year.(data.date), 100 * cycle; color = :blue)
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    return fig
end
