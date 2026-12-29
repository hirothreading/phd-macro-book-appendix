# US unemployment rate and CPI inflation, quarterly, 1950Q1 to 2023Q4, with NBER recessions
# shaded. Inflation is the percentage change of the quarterly average of the CPI from the same
# quarter of the year before.
# Used in the chapter on the monetary DSGE model. Data: quarterly averages of the monthly FRED
# series UNRATE and CPIAUCSL (Bureau of Labor Statistics), and USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2023, 12, 31)

function build_figure()
    unemployment = quarterly_average(load_fred("UNRATE"; first_date = FIRST_DATE, last_date = LAST_DATE))
    # The price index starts a year earlier, for the inflation rates of the first year.
    cpi = quarterly_average(load_fred("CPIAUCSL"; first_date = FIRST_DATE - Year(1), last_date = LAST_DATE))
    inflation = 100 * (cpi.value[5:end] ./ cpi.value[1:end-4] .- 1)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent", xticks = 1950:10:2020)
    recession_bars!(ax, unemployment.date, load_fred("USREC"))
    lines!(ax, decimal_year.(unemployment.date), unemployment.value;
           color = :blue, label = "Unemployment rate")
    lines!(ax, decimal_year.(cpi.date[5:end]), inflation;
           color = :red, label = "CPI inflation, year on year")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
