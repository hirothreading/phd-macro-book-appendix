# The US Beveridge curve: the vacancy rate against the unemployment rate, monthly, December
# 2000 (when the vacancy data start) to December 2024, with a colour for each of four periods.
# Both rates are percentages of the labour force, as in the model. The job openings rate that
# the BLS publishes divides by employment plus openings instead.
# Used in the chapter on the labour market. Data: FRED series JTSJOL (job openings, from the Job
# Openings and Labor Turnover Survey), CLF16OV (labour force) and UNRATE, all from the Bureau of
# Labor Statistics.

using BookCode, CairoMakie, Dates

const PERIODS = [
    (start = Date(2000, 12, 1), stop = Date(2007, 12, 1), color = :blue, marker = :circle),
    (start = Date(2008, 1, 1), stop = Date(2012, 12, 1), color = :red, marker = :diamond),
    (start = Date(2013, 1, 1), stop = Date(2019, 12, 1), color = :green, marker = :rect),
    (start = Date(2020, 1, 1), stop = Date(2024, 12, 1), color = :black, marker = :utriangle),
]

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(size = (600, 420))
    ax = Axis(fig[1, 1]; xlabel = "Unemployment rate, percent",
              ylabel = "Vacancy rate, percent", xticks = 0:2:16, yticks = 0:8)
    for (; start, stop, color, marker) in PERIODS
        data = load_fred(:openings => "JTSJOL", :labour_force => "CLF16OV",
                         :unemployment_rate => "UNRATE"; first_date = start, last_date = stop)
        vacancy_rate = 100 * data.openings ./ data.labour_force
        scatter!(ax, data.unemployment_rate, vacancy_rate; color, marker, markersize = 7,
                 label = Dates.format(start, "yyyy:mm") * "–" * Dates.format(stop, "yyyy:mm"))
    end
    xlims!(ax, 0, 16)
    ylims!(ax, 0, 8)
    axislegend(ax; position = :rt)
    return fig
end
