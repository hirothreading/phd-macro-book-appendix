# Dynamic correlations with detrended output, and the figure that shows them for a whole
# sample and a later part of it. Shared by us_output_money_correlations.jl and
# us_output_prices_rates_correlations.jl, which load it with `include`.

using BookCode, CairoMakie, DataFrames, Dates, LinearAlgebra

const FIRST_DATE = Date(1967, 1, 1)
const LAST_DATE = Date(2008, 6, 30)
const SUBSAMPLE_START = Date(1984, 1, 1)
const LEADS = -8:8                             # j, in quarters

"""
    detrended_log(quarterly) -> DataFrame

The cycle of the log of a quarterly series: the deviation from the two-sided HP trend
(λ = 1600) that is estimated on the dates in `quarterly`.
"""
detrended_log(quarterly) =
    DataFrame(date = quarterly.date, value = hp_filter(log.(quarterly.value)).cycle)

"Quarterly averages of a monthly FRED series from `FIRST_DATE` to `LAST_DATE`."
load_quarterly(series_id) =
    quarterly_average(load_fred(series_id; first_date = FIRST_DATE, last_date = LAST_DATE))

"""
    dynamic_correlations(y, x) -> Vector

The correlation of yₜ with xₜ₊ⱼ for each j in `LEADS`, for two vectors that cover the same
quarters. A pair counts only if both t and t+j are in the sample. A high value at j < 0
means that x leads y.
"""
function dynamic_correlations(y, x)
    T = length(y)
    length(x) == T || error("The two series have to cover the same quarters.")
    return map(LEADS) do j
        quarters = max(1, 1 - j):min(T, T - j)
        correlation(y[quarters], x[quarters .+ j])
    end
end

function correlation(a, b)
    a, b = a .- sum(a) / length(a), b .- sum(b) / length(b)
    return dot(a, b) / (norm(a) * norm(b))
end

"""
    plot_dynamic_correlations(series) -> Figure

Two panels, for the whole sample and for the quarters from `SUBSAMPLE_START`. `series` is a
list of `(; label, data, color, linestyle)`, where `data` has the columns `date` and `value`.
Trends are estimated on the whole sample in both panels.
"""
function plot_dynamic_correlations(series)
    output = detrended_log(load_fred("GDPC1"; first_date = FIRST_DATE, last_date = LAST_DATE))

    set_theme!(textbook_theme())
    fig = Figure()
    panels = ["1967 Q1 – 2008 Q2" => FIRST_DATE, "1984 Q1 – 2008 Q2" => SUBSAMPLE_START]
    axes = map(enumerate(panels)) do (column, (title, start))
        ax = Axis(fig[1, column]; title, xlabel = "Quarters (j)", xticks = -8:2:8, yticks = -0.6:0.2:0.6,
                  ylabel = column == 1 ? "Correlation" : "")
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        vlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        for (; label, data, color, linestyle) in series
            both = innerjoin(output, data; on = :date, renamecols = "_output" => "_other")
            sample = filter(:date => >=(start), both)
            lines!(ax, LEADS, dynamic_correlations(sample.value_output, sample.value_other);
                   label, color, linestyle)
        end
        return ax
    end
    linkyaxes!(axes...)
    Legend(fig[2, 1:2], first(axes); orientation = :horizontal, framevisible = false)
    return fig
end
