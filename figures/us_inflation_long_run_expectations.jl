# US CPI inflation and the median forecast of average CPI inflation over the next ten years in the
# Survey of Professional Forecasters, quarterly, 1991Q4 to 2026Q4, with NBER recessions shaded.
# Inflation is the percentage change of the quarterly average of the index from the same quarter of
# the year before, and ends in 2026Q3. It has no value for 2025Q4, because the index for October
# 2025 was not published.
# Used in the chapter on the effective lower bound. Data: Federal Reserve Bank of Philadelphia,
# Survey of Professional Forecasters, and FRED series CPIAUCSL (Bureau of Labor Statistics) and
# USREC.

include("spf.jl")

"""
    year_on_year_inflation() -> DataFrame

CPI inflation from the same quarter of the year before, in percent. The two quarters are matched by
date, because a quarter without all three months is not in the quarterly series.
"""
function year_on_year_inflation()
    cpi = quarterly_average(load_fred("CPIAUCSL"))
    year_before = DataFrame(date = cpi.date .+ Year(1), base = cpi.value)
    data = innerjoin(cpi, year_before; on = :date)
    return sort!(DataFrame(date = data.date, inflation = 100 * (data.value ./ data.base .- 1)), :date)
end

"The ten-year forecast of each survey, and inflation in the quarter of the survey."
function long_run_expectations()
    surveys = dropmissing(load_spf_forecasts(), :cpi_inflation_10_year)
    expectations = DataFrame(date = surveys.date, expectation = surveys.cpi_inflation_10_year)
    return sort!(leftjoin(expectations, year_on_year_inflation(); on = :date), :date)
end

function build_figure()
    data = long_run_expectations()
    years = decimal_year.(data.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent a year", xticks = 1995:5:2025, yticks = -2:2:8)
    recession_bars!(ax, data.date, load_fred("USREC"))
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, years, coalesce.(data.inflation, NaN); color = :blue, label = "CPI inflation, year on year")
    lines!(ax, years, data.expectation; color = :red, label = "Expected average over the next ten years")
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
