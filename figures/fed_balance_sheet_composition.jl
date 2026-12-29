# Composition of the assets of the Federal Reserve, trillions of dollars, weekly (Wednesdays),
# July 2007 to June 2011. The four parts add up to total assets. "Liquidity facilities and other
# assets" is what is left after securities: mostly lending to financial institutions and to credit
# markets, but also gold, foreign currency and other items (0.09 trillion dollars in July 2007).
# Used in the chapter on financial crises. Data: release H.4.1, Board of Governors of the Federal
# Reserve System, from FRED.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(2007, 7, 1)
const LAST_DATE = Date(2011, 6, 30)

function build_figure()
    data = load_fred(:total_assets => "WALCL",
                     :treasuries => "TREAST",
                     :treasuries_1_to_5_years => "TREAS1T5",
                     :treasuries_5_to_10_years => "TREAS5T10",
                     :treasuries_over_10_years => "TREAS10Y",
                     :agency_debt => "FEDDT",
                     :mbs => "WSHOMCB";
                     first_date = FIRST_DATE, last_date = LAST_DATE)
    long_treasuries = data.treasuries_1_to_5_years + data.treasuries_5_to_10_years +
                      data.treasuries_over_10_years
    short_treasuries = data.treasuries - long_treasuries
    agency = data.agency_debt + data.mbs
    liquidity = data.total_assets - data.treasuries - agency

    # From the bottom of the figure to the top.
    parts = [("Treasuries, 1 year or less", short_treasuries, (:navy, 0.8)),
             ("Treasuries, more than 1 year", long_treasuries, (:skyblue, 0.9)),
             ("Liquidity facilities and other assets", liquidity, (:orange, 0.7)),
             ("Agency debt and MBS", agency, (:green, 0.5))]

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Trillions of dollars", xticks = 2008:2011)
    years = [year(date) + (dayofyear(date) - 1) / daysinyear(date) for date in data.date]
    bottom = zeros(length(years))
    for (label, amount, colour) in parts
        top = bottom + amount / 1e6
        band!(ax, years, bottom, top; color = colour, label)
        lines!(ax, years, top; color = :black, linewidth = 0.6)
        bottom = top
    end
    limits!(ax, first(years), last(years), 0, 3.6)
    axislegend(ax; position = :lt, nbanks = 2)
    return fig
end
