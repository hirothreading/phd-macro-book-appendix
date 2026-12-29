# US interest rates, monthly, January 1967 to September 2008: the 3-month Treasury bill rate,
# the 10-year Treasury rate, the 30-year mortgage rate and the yield on Baa corporate bonds.
# The mortgage rate starts in April 1971.
# Used in the chapter on the monetary DSGE model. Follows the sample of Walsh (2010), "Monetary
# Theory and Policy".
# Data: FRED series TB3MS and GS10 (Federal Reserve Board), MORTG (Freddie Mac, via the
# Federal Reserve Board) and BAA (Moody's).

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1967, 1, 1)
const LAST_DATE = Date(2008, 9, 30)

const RATES = [
    (series_id = "BAA", label = "Baa corporate bond yield", color = :red, linestyle = :solid),
    (series_id = "MORTG", label = "30-year conventional mortgage", color = :darkorange, linestyle = :dash),
    (series_id = "GS10", label = "10-year Treasury, constant maturity", color = :blue, linestyle = :solid),
    (series_id = "TB3MS", label = "3-month Treasury bill", color = :black, linestyle = :solid),
]

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent per year", xticks = 1970:5:2005)
    for (; series_id, label, color, linestyle) in RATES
        rate = load_fred(series_id; first_date = FIRST_DATE, last_date = LAST_DATE)
        lines!(ax, decimal_year.(rate.date), rate.value; label, color, linestyle)
    end
    ylims!(ax, 0, 20)
    axislegend(ax; position = :rt)
    return fig
end
