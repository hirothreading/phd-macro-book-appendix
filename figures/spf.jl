# The Survey of Professional Forecasters, the values it is compared with, and the figure that
# compares the two. Shared by the figures of US forecasts and expectations, which load it with
# `include`.

using BookCode, CSV, CairoMakie, DataFrames, Dates

const SPF_FOLDER = joinpath(@__DIR__, "..", "data", "spf")

const SPF_HELP = """
    To make the files of data/spf/, download five workbooks from the Federal Reserve Bank of
    Philadelphia (data/README.md lists them), then run in the folder of build.jl:
      python3 data/make_spf_files.py <folder with the workbooks>"""

read_spf(file, folder) =
    CSV.read(require_file(joinpath(folder, file), SPF_HELP), DataFrame; comment = "#")

"""
    load_spf_forecasts(folder = SPF_FOLDER) -> DataFrame

The median forecasts of the Survey of Professional Forecasters, in percent a year. `date` is the
first day of the quarter in which the survey was conducted.
"""
load_spf_forecasts(folder = SPF_FOLDER) = read_spf("spf_median_forecasts.csv", folder)

"""
    load_first_releases(folder = SPF_FOLDER) -> DataFrame

US real GDP growth and consumer price inflation as they were first published, in percent a year.
"""
load_first_releases(folder = SPF_FOLDER) = read_spf("first_release_growth.csv", folder)

"""
    quarter_ahead_forecasts(forecast, actual; actuals = load_first_releases()) -> DataFrame

The forecast of each quarter made in the survey of the quarter before, next to the value of
`actuals` for that quarter. `forecast` and `actual` are names of columns, for example
`:real_gdp_growth_next_quarter` and `:real_gdp_growth`. The result has the columns `date` (the
quarter that is forecast), `forecast` and `actual`, for all quarters with a forecast up to the
last one with a value. `actual` is missing for a quarter in between that was not published.
"""
function quarter_ahead_forecasts(forecast, actual; actuals = load_first_releases())
    surveys = load_spf_forecasts()
    forecasts = dropmissing(DataFrame(date = surveys.date .+ Month(3), forecast = surveys[:, forecast]))
    data = leftjoin(forecasts, DataFrame(date = actuals.date, actual = actuals[:, actual]); on = :date)
    sort!(data, :date)
    return data[1:findlast(!ismissing, data.actual), :]
end

"""
    plot_quarter_ahead(data; label, yticks, ylimits) -> Figure

Plot a table from `quarter_ahead_forecasts`, with NBER recessions shaded. Both series are dated
by the quarter that is forecast.
"""
function plot_quarter_ahead(data; label, yticks, ylimits)
    years = decimal_year.(data.date)
    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent, annualised", xticks = 2008:2:2026, yticks)
    recession_bars!(ax, data.date, load_fred("USREC"))
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, years, coalesce.(data.actual, NaN); color = :blue, label)
    lines!(ax, years, data.forecast; color = :red, label = "Forecast made one quarter earlier")
    ylims!(ax, ylimits...)
    Legend(fig[2, 1], ax; orientation = :horizontal, framevisible = false)
    return fig
end
