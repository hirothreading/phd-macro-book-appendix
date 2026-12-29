# US inflation against the unemployment rate, quarterly, 1955Q1 to 2024Q4. Inflation is the
# percentage change of the GDP deflator from the same quarter of the year before. The quarters
# up to 1969 have their own colour: they lie along a Phillips Curve, and the later ones do not.
# Used in the chapter on the New Keynesian model. Data: FRED series GDPDEF (Bureau of Economic
# Analysis) and quarterly averages of the monthly series UNRATE (Bureau of Labor Statistics).

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1955, 1, 1)
const BREAK_DATE = Date(1970, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    unemployment = quarterly_average(
        load_fred("UNRATE"; first_date = FIRST_DATE, last_date = LAST_DATE))
    # The deflator starts a year earlier, for the inflation rates of the first year.
    deflator = load_fred("GDPDEF"; first_date = FIRST_DATE - Year(1), last_date = LAST_DATE)
    inflation = 100 * (deflator.value[5:end] ./ deflator.value[1:end-4] .- 1)
    early = unemployment.date .< BREAK_DATE

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "Unemployment rate, percent", ylabel = "Inflation, percent",
              xticks = 3:13, yticks = 0:2:12)
    scatter!(ax, unemployment.value[.!early], inflation[.!early];
             color = :red, marker = :circle, markersize = 6, label = "1970–2024")
    scatter!(ax, unemployment.value[early], inflation[early];
             color = :blue, marker = :utriangle, markersize = 8, label = "1955–1969")
    axislegend(ax; position = :rt)
    return fig
end
