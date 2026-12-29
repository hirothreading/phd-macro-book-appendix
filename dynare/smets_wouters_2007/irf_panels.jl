# The four panels that the impulse response figures of this folder share.

using BookCode, CairoMakie, CSV, DataFrames

const PANELS = ["Y" => "Output", "L" => "Hours", "pi" => "Inflation", "R" => "Interest rate"]

"Posterior mean and 10th and 90th percentiles of the responses to one shock, by variable."
function posterior_irfs(shock)
    irfs = CSV.read(joinpath(@__DIR__, "results", "posterior_irfs.csv"), DataFrame)
    return Dict(variable => irfs[irfs.shock .== shock .&& irfs.variable .== variable, :]
                for (variable, _) in PANELS)
end

"The axis of one panel, with its zero line."
function panel_axis(fig, k)
    row, column = fldmod1(k, 2)
    ax = Axis(fig[row, column]; title = PANELS[k].second, xlabel = row == 2 ? "Quarters" : "",
              ylabel = column > 1 ? "" : row == 1 ? "Percent" : "Percentage points")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    return ax
end

"The responses to one shock: the posterior mean, and the 10 to 90 percent interval shaded."
function draw_irfs_with_band(shock)
    irfs = posterior_irfs(shock)
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 420))
    for (k, (variable, _)) in enumerate(PANELS)
        (; period, mean, p10, p90) = irfs[variable]
        ax = panel_axis(fig, k)
        band!(ax, period, p10, p90; color = (:blue, 0.15))
        lines!(ax, period, mean; color = :blue)
    end
    return fig
end
