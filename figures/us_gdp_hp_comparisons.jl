# US real GDP and its two-sided HP trends for λ = 400, 800 and 1600, quarterly, 2000Q1 to
# 2024Q4, with NBER recessions shaded. The filter is applied to log real GDP from 1950Q1, as
# in the other figures of the chapter, and the trends are converted back to dollars.
# Used in the introduction. Data: FRED series GDPC1 (Bureau of Economic Analysis) and USREC.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1950, 1, 1)
const LAST_DATE = Date(2024, 12, 31)
const FIRST_DATE_SHOWN = Date(2000, 1, 1)

function build_figure()
    data = load_fred(:gdp => "GDPC1"; first_date = FIRST_DATE, last_date = LAST_DATE)
    shown = data.date .>= FIRST_DATE_SHOWN
    years = decimal_year.(data.date[shown])

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Billions of chained 2017 dollars", xticks = 2000:5:2025,
              yticks = 15000:2500:22500)
    recession_bars!(ax, data.date[shown], load_fred("USREC"))
    lines!(ax, years, data.gdp[shown]; color = :black, linewidth = 1, label = "Real GDP")
    for (λ, color) in [(400, :red), (800, :green), (1600, :blue)]
        trend = exp.(hp_filter(log.(data.gdp); λ).trend)
        lines!(ax, years, trend[shown]; color, label = "HP trend, λ = $λ")
    end
    axislegend(ax; position = :lt)
    return fig
end
