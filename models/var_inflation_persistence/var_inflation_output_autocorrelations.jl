# Autocorrelations of US inflation and the output gap implied by the VAR of Fuhrer and Moore in
# inflation, the 3-month Treasury bill rate and the output gap. Each panel is the correlation of
# one variable with another, 0 to 40 quarters earlier. Quarterly, 1965Q1 to 1990Q4.
# Used in the chapter on the New Keynesian model. Data: FRED series OUTNFB, IPDNBS, B230RC0Q173SBEA
# and TB3MS.

include("fuhrer_moore.jl")
using CairoMakie

function build_figure()
    correlations = autocorrelations(estimate_fuhrer_moore(); max_lag = 40)
    variables = ["Inflation" => 1, "Output" => 3]
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 420))
    for (row, (name, i)) in enumerate(variables), (column, (lagged_name, j)) in enumerate(variables)
        ax = Axis(fig[row, column]; title = "$name, lagged $(lowercase(lagged_name))",
                  xlabel = row == 2 ? "Lag in quarters" : "",
                  ylabel = column == 1 ? "Correlation" : "", yticks = -1:0.5:1)
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        lines!(ax, 0:40, correlations[:, i, j]; color = :blue)
        ylims!(ax, -1, 1.05)
    end
    return fig
end
