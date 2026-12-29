# Four measures of US inflation, quarterly, 2001Q1 to 2007Q3: the consumer price index (CPI) and
# the price index of personal consumption expenditures (PCE), each with and without food and
# energy ("core"). Inflation is the percentage change of the quarterly average of the index from
# the same quarter of the year before.
# Used in the chapter on financial crises. Data: FRED series CPIAUCSL and CPILFESL (Bureau of Labor
# Statistics), and PCEPI and PCEPILFE (Bureau of Economic Analysis).

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(2001, 1, 1)
const LAST_DATE = Date(2007, 9, 30)

const PRICE_INDICES = [
    (series_id = "CPIAUCSL", label = "CPI", color = :red, linestyle = :solid),
    (series_id = "CPILFESL", label = "Core CPI", color = :red, linestyle = :dash),
    (series_id = "PCEPI", label = "PCE", color = :blue, linestyle = :solid),
    (series_id = "PCEPILFE", label = "Core PCE", color = :blue, linestyle = :dash),
]

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent, year on year", xticks = 2001:2007)
    for (; series_id, label, color, linestyle) in PRICE_INDICES
        # The index starts a year earlier, for the inflation rates of the first year.
        index = quarterly_average(
            load_fred(series_id; first_date = FIRST_DATE - Year(1), last_date = LAST_DATE))
        inflation = 100 * (index.value[5:end] ./ index.value[1:end-4] .- 1)
        lines!(ax, decimal_year.(index.date[5:end]), inflation; label, color, linestyle)
    end
    ylims!(ax, 0, 4.5)
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
