# The labour share in the US non-farm business sector: labour compensation, with that of the
# self-employed, over output, as an index (2017 = 100). Quarterly, 1947Q1 to 2024Q4, with NBER
# recessions shaded.
# Used in the chapter on the New Keynesian model. Data: FRED series PRS85006173 (Bureau of Labor
# Statistics) and USREC.

using BookCode, CairoMakie, Dates

const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    data = load_fred("PRS85006173"; last_date = LAST_DATE)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Labour share, index (2017 = 100)", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, decimal_year.(data.date), data.value; color = :blue)
    return fig
end
