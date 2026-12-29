# The rule of Taylor (1993) on US data, and the figure that compares it with the federal funds
# rate. Shared by us_taylor_rule_funds_rate.jl and us_taylor_rule_funds_rate_2000s.jl, which
# load it with `include`.

using BookCode, CairoMakie, DataFrames, Dates

"""
    taylor_rule(inflation, output_gap)

The interest rate that the rule of Taylor (1993) prescribes, iₜ = 2 + πₜ + 0.5(πₜ − 2) + 0.5xₜ,
with every variable in percent. The neutral real rate and the inflation target are both 2.
"""
taylor_rule(inflation, output_gap) = 2 + inflation + 0.5 * (inflation - 2) + 0.5 * output_gap

"""
    funds_rate_and_rule(first_date, last_date) -> DataFrame

The federal funds rate and the rates that the rule prescribes with headline and with core CPI
inflation, quarterly. Monthly data are averaged over the quarter. Inflation is the percentage
change of the price index from the same quarter of the year before, and the output gap is the
percentage deviation of real GDP from the Congressional Budget Office's potential output.
"""
function funds_rate_and_rule(first_date, last_date)
    gdp = load_fred(:actual => "GDPC1", :potential => "GDPPOT"; first_date, last_date)
    output_gap = 100 * (gdp.actual ./ gdp.potential .- 1)
    return DataFrame(
        date = gdp.date,
        funds_rate = quarterly_average(load_fred("FEDFUNDS"; first_date, last_date)).value,
        rule_headline = taylor_rule.(inflation("CPIAUCSL", first_date, last_date), output_gap),
        rule_core = taylor_rule.(inflation("CPILFESL", first_date, last_date), output_gap))
end

"Year-on-year inflation, quarterly, from a monthly price index on FRED."
function inflation(series_id, first_date, last_date)
    # The index starts a year earlier, for the inflation rates of the first year.
    index = quarterly_average(load_fred(series_id; first_date = first_date - Year(1), last_date))
    return 100 * (index.value[5:end] ./ index.value[1:end-4] .- 1)
end

"Plot the funds rate and the two rules, with NBER recessions shaded."
function plot_taylor_rule(first_date, last_date; xticks)
    rates = funds_rate_and_rule(first_date, last_date)
    years = decimal_year.(rates.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent per year", xticks, yticks = -4:2:10)
    recession_bars!(ax, rates.date, load_fred("USREC"))
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, years, rates.funds_rate; color = :black, linewidth = 2, label = "Federal funds rate")
    lines!(ax, years, rates.rule_headline; color = :red, label = "Taylor rule, headline CPI")
    lines!(ax, years, rates.rule_core; color = :blue, label = "Taylor rule, core CPI")
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
