# The plot that all five figures use: one shock, with and without the financial accelerator.

using BookCode, CairoMakie

const CASE_STYLES = [(; color = :blue, linestyle = :solid), (; color = :red, linestyle = :dash)]

"""
    accelerator_grid(shock; parameters...) -> Figure

Responses of output, investment, the nominal interest rate and the external finance premium to
one of the `SHOCKS`, for each of the `ACCELERATOR_CASES`. The interest rate and the premium are
multiplied by four, so they are annual rates in percentage points. Keyword arguments replace
parameters of the calibration. The zero line is grey, so that it does not look like a response.
"""
function accelerator_grid(shock::Symbol; parameters...)
    irfs = [responses(AcceleratorParameters(; υ, parameters...), shock)
            for (_, υ) in ACCELERATOR_CASES]
    panels = [("Output", "Percent", [irf.Y for irf in irfs]),
              ("Investment", "Percent", [irf.I for irf in irfs]),
              ("Nominal interest rate", "Percentage points", [4 * irf.rn for irf in irfs]),
              ("External finance premium", "Percentage points", [4 * irf.premium for irf in irfs])]

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 500))
    for (i, (title, ylabel, paths)) in enumerate(panels)
        row, column = fldmod1(i, 2)
        ax = Axis(fig[row, column]; title, ylabel, xlabel = row == 2 ? "Quarters" : "",
                  xticks = 0:4:12)
        hlines!(ax, 0; color = :gray60, linewidth = 1)
        for ((case, _), path, style) in zip(ACCELERATOR_CASES, paths, CASE_STYLES)
            lines!(ax, 0:length(path)-1, path; label = case, style...)
        end
    end
    # Every plot has the same lines, so the legend can take them from the first one.
    Legend(fig[3, 1:2], content(fig[1, 1]); orientation = :horizontal, framevisible = false)
    return fig
end
