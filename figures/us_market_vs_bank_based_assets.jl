# Total financial assets of market-based and of bank-based intermediaries in the US at the end of
# 2007Q2, trillions of dollars. The amounts are the current estimates of the Financial Accounts.
# They differ from those published in 2007, above all for security brokers and dealers.
# Used in the chapter on financial crises. Data: Financial Accounts of the United States (Z.1),
# Board of Governors of the Federal Reserve System, from FRED.

using BookCode, CairoMakie, Dates

const QUARTER = Date(2007, 4, 1)

# Name and FRED series, from the bottom of each bar to the top.
const MARKET_BASED = ["ABS issuers" => "BOGZ1FL674090005Q",
                      "Brokers and dealers" => "BOGZ1FL664090005Q",
                      "Finance companies" => "BOGZ1FL614090005Q",
                      "GSE mortgage pools" => "AGSEBMPTCMAHDFS",
                      "GSEs" => "BOGZ1FL404090005Q"]
const BANK_BASED = ["Credit unions" => "BOGZ1FL474090005Q",
                    "Foreign banking offices" => "BOGZ1FL754090005Q",
                    "US-chartered banks and\nsavings institutions" => "BOGZ1FL764090005Q"]

const COLOURS = [(:orange, 0.45), (:green, 0.35), (:gold, 0.45), (:skyblue, 0.6), (:blue, 0.3)]

"Assets in `QUARTER`, trillions of dollars."
assets(series_id) = only(load_fred(series_id; first_date = QUARTER, last_date = QUARTER).value) / 1e6

"Draw one stacked bar at `position`, with the name and the amount in each segment."
function stacked_bar!(ax, position, sectors)
    bottom = 0.0
    for ((name, series_id), colour) in zip(sectors, COLOURS)
        amount = assets(series_id)
        barplot!(ax, [position], [bottom + amount]; fillto = bottom, width = 0.75,
                 color = colour, strokecolor = :black, strokewidth = 0.8)
        text!(ax, position, bottom + amount / 2; fontsize = 11, align = (:center, :center),
              text = "$name $(round(amount; digits = 1))")
        bottom += amount
    end
    text!(ax, position, bottom; text = "Total $(round(bottom; digits = 1))", font = :bold,
          align = (:center, :bottom), offset = (0, 3))
end

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(size = (700, 500))
    ax = Axis(fig[1, 1]; ylabel = "Trillions of dollars",
              xticks = ([1, 2], ["Market-based", "Bank-based"]), xticksvisible = false)
    stacked_bar!(ax, 1, MARKET_BASED)
    stacked_bar!(ax, 2, BANK_BASED)
    limits!(ax, 0.5, 2.5, 0, 23)
    return fig
end
