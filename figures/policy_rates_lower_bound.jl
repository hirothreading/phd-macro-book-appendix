# Policy rates of the United States, the euro area, the United Kingdom and Japan, monthly
# averages, January 1995 to November 2026: the effective federal funds rate, the ECB's deposit
# facility rate (from January 1999), the sterling overnight index average, SONIA (from January
# 1997), and the overnight call rate of Japan. All but the ECB's are market rates that the
# central bank steers. Some charts of policy rates use the ECB's main refinancing rate until
# May 2012, which is not shown.
# Used in the chapter on the effective lower bound. Data: FRED series FEDFUNDS (Federal Reserve
# Board), ECBDFR (European Central Bank), IUDSOIA (Bank of England) and IRSTCI01JPM156N (OECD).

using BookCode, CairoMakie, DataFrames, Dates, Statistics

const FIRST_DATE = Date(1995, 1, 1)
const LAST_DATE = Date(2026, 11, 30)

const POLICY_RATES = [
    (series_id = "FEDFUNDS", label = "United States", color = :green),
    (series_id = "ECBDFR", label = "Euro area", color = :blue),
    (series_id = "IUDSOIA", label = "United Kingdom", color = :red),
    (series_id = "IRSTCI01JPM156N", label = "Japan", color = :purple),
]

"The mean of the observations in each month, dated by the first day of the month."
function monthly_average(data)
    observed = dropmissing(data)
    months = groupby(transform(observed, :date => ByRow(firstdayofmonth) => :date), :date)
    return sort!(combine(months, :value => mean => :value), :date)
end

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent per year", xticks = 1995:5:2025, yticks = 0:2:8)
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    for (; series_id, label, color) in POLICY_RATES
        rate = monthly_average(load_fred(series_id; first_date = FIRST_DATE, last_date = LAST_DATE))
        lines!(ax, decimal_year.(rate.date), rate.value; label, color)
    end
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
