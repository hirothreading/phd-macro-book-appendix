# The liquidity pool of Bear Stearns (cash and other highly liquid assets of the holding company),
# billions of dollars, daily, 22 February to 13 March 2008.
# Used in the chapter on financial crises. Data: letter from the Chairman of the SEC to the Basel
# Committee, 20 March 2008, data/other/bear_stearns_liquidity_2008.csv.

using BookCode, CSV, CairoMakie, DataFrames, Dates

const LIQUIDITY_FILE = joinpath(@__DIR__, "..", "data", "other", "bear_stearns_liquidity_2008.csv")

load_liquidity() = CSV.read(LIQUIDITY_FILE, DataFrame; comment = "#")

function build_figure()
    data = load_liquidity()
    days = 1:nrow(data)
    labelled = 1:4:nrow(data)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Billions of dollars",
              xticks = (labelled, Dates.format.(data.date[labelled], "d u")))
    scatterlines!(ax, days, data.liquidity; color = :blue, markersize = 6)
    ylims!(ax, 0, 25)
    return fig
end
