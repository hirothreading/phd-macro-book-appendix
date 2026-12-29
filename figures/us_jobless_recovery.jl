# US labour productivity growth and the unemployment rate, quarterly, 2001Q1 to 2007Q3, with
# NBER recessions shaded. Productivity is output per hour in the non-farm business sector, and
# its growth is the percentage change from the same quarter of the year before.
# Used in the chapter on financial crises. Data: FRED series OPHNFB and quarterly averages of the
# monthly series UNRATE (both from the Bureau of Labor Statistics), and USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(2001, 1, 1)
const LAST_DATE = Date(2007, 9, 30)

function build_figure()
    unemployment = quarterly_average(
        load_fred("UNRATE"; first_date = FIRST_DATE, last_date = LAST_DATE))
    # Productivity starts a year earlier, for the growth rates of the first year.
    productivity = load_fred("OPHNFB"; first_date = FIRST_DATE - Year(1), last_date = LAST_DATE)
    growth = 100 * (productivity.value[5:end] ./ productivity.value[1:end-4] .- 1)
    years = decimal_year.(unemployment.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent", xticks = 2001:2007)
    recession_bars!(ax, unemployment.date, load_fred("USREC"))
    scatterlines!(ax, years, unemployment.value; color = :red, markersize = 6,
                  label = "Unemployment rate")
    scatterlines!(ax, years, growth; color = :blue, marker = :diamond, markersize = 8,
                  label = "Growth of output per hour, year on year")
    ylims!(ax, 0, 7)
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
