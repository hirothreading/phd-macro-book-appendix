# US real GDP in chained 2017 dollars, quarterly, 1950Q1 to 2024Q4, with NBER recessions shaded.
# Used in the introduction. Data: FRED series GDPC1 (Bureau of Economic Analysis) and USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)

function build_figure()
    data = load_fred(:gdp => "GDPC1"; first_date = FIRST_DATE, last_date = LAST_DATE)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Billions of chained 2017 dollars", xticks = 1950:10:2020,
              yticks = (5000:5000:20000, string.(5000:5000:20000)))
    recession_bars!(ax, data.date, load_fred("USREC"))
    lines!(ax, decimal_year.(data.date), data.gdp; color = :blue)
    return fig
end
