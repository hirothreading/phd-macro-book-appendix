# Plots of impulse responses.

"""
    irf_grid(panels; columns = 3, xlabel = "Periods", ylabel = "Percent") -> Figure

A grid of small plots, one for each `title => responses` pair in `panels`, filled row by row.
The first element of `responses` is the period of the shock, period 0. The zero line is dashed.

```julia
irf_grid(["Consumption" => 100 * W[:, 1], "Capital" => 100 * W[:, 2]])
```
"""
function irf_grid(panels; columns::Integer = 3, xlabel = "Periods", ylabel = "Percent")
    n_rows = cld(length(panels), columns)
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 40 + 190 * n_rows))
    for (i, (title, responses)) in enumerate(panels)
        row, column = fldmod1(i, columns)
        # The lowest plot of each column carries the label of the horizontal axis.
        lowest = i + columns > length(panels)
        ax = Axis(fig[row, column]; title, xlabel = lowest ? xlabel : "",
                  ylabel = column == 1 ? ylabel : "")
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        lines!(ax, 0:length(responses)-1, responses; color = :blue)
    end
    return fig
end
