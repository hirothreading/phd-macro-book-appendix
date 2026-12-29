# Deviations of US real GDP and real consumption from their two-sided HP trends, quarterly,
# 1950Q1 to 2024Q4, with NBER recessions shaded. The filter (λ = 1600) is applied to the log
# of each series, and the deviations are 100 times the log deviation.
# Used in the introduction. Data: FRED series GDPC1 and PCECC96 (Bureau of Economic Analysis) and
# USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    data = load_fred(:gdp => "GDPC1", :consumption => "PCECC96";
                     first_date = FIRST_DATE, last_date = LAST_DATE)
    gdp_cycle = hp_filter(log.(data.gdp)).cycle
    consumption_cycle = hp_filter(log.(data.consumption)).cycle
    years = decimal_year.(data.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent deviation from HP trend", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, years, 100 * gdp_cycle; color = :blue, label = "GDP")
    lines!(ax, years, 100 * consumption_cycle; color = :red, label = "Consumption")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    axislegend(ax; position = :lb)
    return fig
end
