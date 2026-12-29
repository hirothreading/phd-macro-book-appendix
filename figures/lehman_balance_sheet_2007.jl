# The balance sheet of Lehman Brothers on 30 November 2007, percent of total assets. Short-term
# liabilities (collateralised borrowing, short positions, payables, and short-term debt and
# deposits) are in red.
# Used in the chapter on financial crises. Data: Lehman Brothers' Form 10-Q for the quarter ended
# 31 May 2008, data/other/lehman_balance_sheet_2007.csv.

using BookCode, CSV, CairoMakie, DataFrames

const BALANCE_SHEET_FILE = joinpath(@__DIR__, "..", "data", "other", "lehman_balance_sheet_2007.csv")
const SHORT_TERM = ["Collateralised borrowing", "Short positions", "Payables",
                    "Short-term debt and deposits"]

load_balance_sheet() = CSV.read(BALANCE_SHEET_FILE, DataFrame; comment = "#")

"The groups of one side of the balance sheet, largest first, with their `share` in percent."
function shares(balance_sheet, side)
    items = filter(:side => ==(side), balance_sheet)
    groups = combine(groupby(items, :group), :amount => sum => :amount)
    groups.share = 100 * groups.amount / sum(groups.amount)
    return sort!(groups, :share; rev = true)
end

function plot_shares!(position, groups; title, colours)
    rows = nrow(groups):-1:1
    ax = Axis(position; title, xlabel = "Percent of total assets", yticks = (rows, groups.group),
              yticksvisible = false)
    barplot!(ax, rows, groups.share; direction = :x, color = colours, gap = 0.3,
             bar_labels = string.(round.(Int, groups.share)))
    limits!(ax, 0, 52, 0.4, nrow(groups) + 0.6)
end

function build_figure()
    balance_sheet = load_balance_sheet()
    assets = shares(balance_sheet, "Assets")
    liabilities = shares(balance_sheet, "Liabilities and equity")
    is_short_term = in.(liabilities.group, Ref(SHORT_TERM))

    set_theme!(textbook_theme())
    fig = Figure(size = (760, 340))
    plot_shares!(fig[1, 1], assets; title = "Assets", colours = (:blue, 0.6))
    plot_shares!(fig[1, 2], liabilities; title = "Liabilities and equity",
                 colours = [short ? (:red, 0.7) : (:gray, 0.6) for short in is_short_term])
    Legend(fig[2, 1:2], [PolyElement(color = (:red, 0.7)), PolyElement(color = (:gray, 0.6))],
           ["Short-term liabilities", "Long-term debt and equity"]; orientation = :horizontal,
           framevisible = false)
    return fig
end
