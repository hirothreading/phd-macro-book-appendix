# US consumption and investment as shares of GDP, quarterly, 1950Q1 to 2024Q4, with NBER
# recessions shaded. The shares are ratios of current-dollar series: personal consumption
# expenditures and gross private domestic investment over GDP. Chained-dollar series do not add
# up to GDP, so their ratios are not shares.
# Used in the introduction. Data: FRED series PCEC, GPDI and GDP (Bureau of Economic Analysis) and
# USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    data = load_fred(:gdp => "GDP", :consumption => "PCEC", :investment => "GPDI";
                     first_date = FIRST_DATE, last_date = LAST_DATE)
    years = decimal_year.(data.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Ratio to GDP", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, years, data.consumption ./ data.gdp; color = :red, label = "C/Y")
    lines!(ax, years, data.investment ./ data.gdp; color = :blue, label = "I/Y")
    axislegend(ax; position = :rc)
    return fig
end
