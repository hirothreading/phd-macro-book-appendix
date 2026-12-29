# Optimal responses of the output gap, inflation, the tax rate and government debt to an
# unexpected fiscal stress of 10 percent of the government's debt, when only distortionary
# taxes are available. Used in the chapter on optimal monetary policy.

using BookCode, CairoMakie

include("model.jl")

function build_figure(; periods = 12)
    p = TaxesDebtParameters()
    t = -2:periods
    response = fiscal_stress(p; periods, f = 10.0)
    with_past(path) = [0.0; 0.0; path]       # two periods in steady state before the shock

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 460))
    panels = [("Output Gap", response.x, "Percent"),
              ("Inflation", response.π, "Percent per quarter"),
              ("Tax Rate", p.τ * response.tax, "Percentage points"),
              ("Government Debt", response.debt, "Percent")]
    for (i, (title, path, ylabel)) in enumerate(panels)
        row, column = fldmod1(i, 2)
        ax = Axis(fig[row, column]; title, ylabel, xticks = 0:2:periods, xlabel = row == 2 ? "Quarters" : "")
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        scatterlines!(ax, t, with_past(path); color = :blue, marker = :circle, markersize = 8)
    end
    return fig
end
