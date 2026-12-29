# The plot of impulse responses with confidence bands that the VAR figures share.

using BookCode, CairoMakie

"""
    response_grid(panels; ylabels) -> Figure

A grid of small plots, filled row by row, like `irf_grid`. Each panel is a named tuple
`(; title, path, lower, upper)`: the responses from period 0 on, and the bounds of the confidence
band, which is shaded. `ylabels` has the label of the vertical axis for each row.
"""
function response_grid(panels; ylabels)
    n_rows = length(ylabels)
    columns = cld(length(panels), n_rows)
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 40 + 190 * n_rows))
    for (k, (; title, path, lower, upper)) in enumerate(panels)
        row, column = fldmod1(k, columns)
        periods = 0:length(path)-1
        ax = Axis(fig[row, column]; title, xlabel = row == n_rows ? "Quarters" : "",
                  ylabel = column == 1 ? ylabels[row] : "")
        band!(ax, periods, lower, upper; color = (:blue, 0.15))
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        lines!(ax, periods, path; color = :blue)
    end
    return fig
end
