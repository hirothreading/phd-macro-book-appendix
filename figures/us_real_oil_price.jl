# The real price of West Texas Intermediate crude oil, monthly, January 1974 to March 2015, in
# March 2015 US dollars a barrel. The nominal price is deflated with the consumer price index.
# Used in the section on vector autoregressions. Data: FRED series WTISPLC and CPIAUCSL.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1974, 1, 1)
const LAST_DATE = Date(2015, 3, 1)

function build_figure()
    data = load_fred(:oil => "WTISPLC", :cpi => "CPIAUCSL";
                     first_date = FIRST_DATE, last_date = LAST_DATE)
    real_price = data.oil .* last(data.cpi) ./ data.cpi     # in dollars of the last month

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "March 2015 US dollars a barrel", xticks = 1975:5:2015)
    lines!(ax, decimal_year.(data.date), real_price; color = :blue)
    ylims!(ax, 0, nothing)
    return fig
end
