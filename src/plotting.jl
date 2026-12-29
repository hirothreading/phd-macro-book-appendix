# The look of the figures, and saving them.

const FIGURE_OUTPUT = joinpath(@__DIR__, "..", "output", "figures")

"""
    textbook_theme() -> Theme

The Makie theme of every figure. Figure scripts apply it with `set_theme!`.
"""
function textbook_theme()
    return Theme(
        size = (700, 400),
        figure_padding = 10,
        backgroundcolor = :white,
        fontsize = 12,
        Axis = (
            backgroundcolor = :white,
            xgridvisible = false,
            ygridvisible = false,
            xtickalign = 1,
            ytickalign = 1,
            xticksize = 4,
            yticksize = 4,
            spinewidth = 0.8,
            xlabelpadding = 5,
            ylabelpadding = 5,
        ),
        Lines = (linewidth = 1.5,),
    )
end

"""
    decimal_year(date) -> Float64

The position of a month on a horizontal axis measured in years: the start of 1950 is 1950.0
and the start of April 1950 is 1950.25. An observation that FRED dates by the first day of
its period is therefore plotted at the start of the period. The day of the month is ignored.
"""
decimal_year(date) = year(date) + (month(date) - 1) / 12

"""
    recession_bars!(ax, dates, usrec; period = Month(3))

Shade the NBER recessions behind a series that is plotted against `decimal_year.(dates)`.

`usrec` is the monthly FRED series USREC, as returned by `load_fred("USREC")`. It is 1 from
the month after a peak to the month of the trough. A bar runs from the start of the first of
these months to the end of the last one, so its width is the length of the recession,
whatever the frequency of the plotted series.

`period` is the length of one observation, `Month(3)` for quarterly and `Year(1)` for annual
data. Months before the first observation or after the end of the last one are not shaded.
"""
function recession_bars!(ax, dates, usrec; period = Month(3))
    in_sample = first(dates) .<= usrec.date .< last(dates) + period
    recession_months = usrec.date[in_sample .&& usrec.value .== 1]
    starts = filter(date -> date - Month(1) ∉ recession_months, recession_months)
    ends = filter(date -> date + Month(1) ∉ recession_months, recession_months) .+ Month(1)
    for (start, stop) in zip(starts, ends)
        vspan!(ax, decimal_year(start), decimal_year(stop); color = (:gray, 0.2))
    end
    return ax
end

"""
    save_figure(figure, id) -> path

Save a figure as `output/figures/<id>.pdf`.
"""
function save_figure(figure, id::AbstractString)
    mkpath(FIGURE_OUTPUT)
    path = joinpath(FIGURE_OUTPUT, "$id.pdf")
    save(path, figure)
    return path
end
