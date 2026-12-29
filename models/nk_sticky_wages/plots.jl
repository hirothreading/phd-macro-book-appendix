# The plot that compares the three cases: sticky prices and wages, only prices, only wages.

using BookCode, CairoMakie

const REGIME_STYLES = [(; color = :blue, linestyle = :solid), (; color = :red, linestyle = :dash),
                       (; color = :black, linestyle = :dot)]

"""
    regime_grid(panels; columns = 3) -> Figure

Like `irf_grid`, with one line for each element of `REGIMES` in every plot. `panels` is a list
of `title => paths`, where `paths` holds the responses in the order of `REGIMES`. The legend
is below the plots. The zero line is grey, so that it does not look like one of the responses.
"""
function regime_grid(panels; columns::Integer = 3)
    n_rows = cld(length(panels), columns)
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 70 + 190 * n_rows))
    for (k, (title, paths)) in enumerate(panels)
        row, column = fldmod1(k, columns)
        lowest = k + columns > length(panels)
        ax = Axis(fig[row, column]; title, xlabel = lowest ? "Periods" : "",
                  ylabel = column == 1 ? "Percent" : "")
        hlines!(ax, 0; color = :gray60, linewidth = 1)
        for ((regime, _), path, style) in zip(REGIMES, paths, REGIME_STYLES)
            lines!(ax, 0:length(path)-1, path; label = regime, style...)
        end
    end
    # Every plot has the same lines, so the legend can take them from the first one.
    Legend(fig[n_rows+1, 1:columns], content(fig[1, 1]); orientation = :horizontal,
           framevisible = false)
    return fig
end
