# Unemployment rates in six advanced economies, quarterly, 1983Q1 to 2022Q4: the euro area,
# the United States and Japan (top), and France, Italy and the United Kingdom (bottom).
# The rates are the OECD's harmonised rates, seasonally adjusted. That of the euro area (19
# countries) starts in 1990Q3 and ends in 2022Q4, which is why the figure ends there.
# Used in the chapter on the labour market. Data: FRED series LRHUTTTTxxQ156S (OECD), where xx is
# the area.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1983, 1, 1)
const LAST_DATE = Date(2022, 12, 31)

const TOP_PANEL = [
    (series_id = "LRHUTTTTEZQ156S", label = "Euro area", color = :blue, linestyle = :solid),
    (series_id = "LRHUTTTTUSQ156S", label = "United States", color = :red, linestyle = :solid),
    (series_id = "LRHUTTTTJPQ156S", label = "Japan", color = :black, linestyle = :dash),
]
const BOTTOM_PANEL = [
    (series_id = "LRHUTTTTFRQ156S", label = "France", color = :blue, linestyle = :solid),
    (series_id = "LRHUTTTTITQ156S", label = "Italy", color = :red, linestyle = :solid),
    (series_id = "LRHUTTTTGBQ156S", label = "United Kingdom", color = :black, linestyle = :dash),
]

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(size = (700, 600))
    for (row, panel) in enumerate((TOP_PANEL, BOTTOM_PANEL))
        ax = Axis(fig[row, 1]; ylabel = "Percent of the labour force",
                  xticks = 1985:5:2020, yticks = 0:5:15)
        for (; series_id, label, color, linestyle) in panel
            # Each series is read on its own, because the euro area's is shorter.
            rate = load_fred(series_id; first_date = FIRST_DATE, last_date = LAST_DATE)
            lines!(ax, decimal_year.(rate.date), rate.value; label, color, linestyle)
        end
        xlims!(ax, 1982.5, 2023.5)
        ylims!(ax, 0, 15)
        Legend(fig[row, 2], ax; framevisible = false, halign = :left)
    end
    return fig
end
