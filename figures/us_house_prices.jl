# US house prices, monthly, January 2000 to December 2010: the S&P Case-Shiller index of prices
# in 20 cities, seasonally adjusted, January 2000 = 100. A line marks the month of the peak.
# Used in the chapter on financial crises. Data: FRED series SPCS20RSA (S&P Dow Jones Indices).

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(2000, 1, 1)
const LAST_DATE = Date(2010, 12, 31)

function build_figure()
    prices = load_fred("SPCS20RSA"; first_date = FIRST_DATE, last_date = LAST_DATE)
    peak = prices.date[argmax(prices.value)]

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Index, January 2000 = 100", xticks = 2000:2011,
              yticks = 100:20:220)
    vlines!(ax, decimal_year(peak); color = :gray, linestyle = :dash, linewidth = 1)
    text!(ax, decimal_year(peak) + 0.1, 110; text = "Peak: " * Dates.format(peak, "U yyyy"))
    lines!(ax, decimal_year.(prices.date), prices.value; color = :blue)
    ylims!(ax, 90, 220)
    return fig
end
