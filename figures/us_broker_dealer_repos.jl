# Overnight repos and term repos of the US primary dealers, and equity of all US security brokers
# and dealers, relative to the assets of all brokers and dealers, percent, quarterly, 1998Q1 to
# 2007Q4. The repos are those of the last reporting day (a Wednesday) of the quarter.
# The two sources cover different firms and count repos differently: in 2007Q2 the primary dealers
# report 3.9 trillion dollars of repos, and the Financial Accounts 3.0 trillion for all brokers and
# dealers. The lines for repos are therefore ratios to assets, not shares of the balance sheet.
# Used in the chapter on financial crises. Data: Federal Reserve Bank of New York, Primary Dealer
# Statistics, data/other/primary_dealer_repos.csv; assets and liabilities from the Financial
# Accounts of the United States (Z.1), Board of Governors of the Federal Reserve System, from FRED.

using BookCode, CSV, CairoMakie, DataFrames, Dates

const REPO_FILE = joinpath(@__DIR__, "..", "data", "other", "primary_dealer_repos.csv")
const FIRST_DATE = Date(1998, 1, 1)
const LAST_DATE = Date(2007, 12, 31)

"Repos of the primary dealers on the last Wednesday of each quarter, dated by its first day."
function quarter_end_repos()
    weekly = CSV.read(REPO_FILE, DataFrame; comment = "#")
    quarters = groupby(transform(weekly, :date => ByRow(firstdayofquarter) => :date), :date)
    return combine(quarters, :overnight => last => :overnight, :term => last => :term)
end

function build_figure()
    accounts = load_fred(:assets => "BOGZ1FL664090005Q", :liabilities => "BOGZ1FL664190005Q";
                         first_date = FIRST_DATE, last_date = LAST_DATE)
    data = sort!(innerjoin(quarter_end_repos(), accounts; on = :date), :date)
    years = decimal_year.(data.date)
    equity = data.assets - data.liabilities

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Relative to assets, percent", xticks = 1998:2:2008)
    lines!(ax, years, 100 * data.overnight ./ data.assets; color = :blue, label = "Overnight repos")
    lines!(ax, years, 100 * data.term ./ data.assets; color = :red, label = "Term repos")
    lines!(ax, years, 100 * equity ./ data.assets; color = :black, label = "Equity")
    ylims!(ax, 0, 55)
    axislegend(ax; position = :lt, orientation = :horizontal)
    return fig
end
