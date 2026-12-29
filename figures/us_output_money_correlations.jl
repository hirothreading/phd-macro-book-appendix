# Dynamic correlations of US real GDP in quarter t with the monetary base (M₀), M1 and M2 in
# quarter t+j, quarterly, 1967Q1 to 2008Q2 and 1984Q1 to 2008Q2. All series are logs, as
# deviations from an HP trend (λ = 1600) estimated on 1967Q1 to 2008Q2.
# Used in the chapter on the monetary DSGE model. Follows the sample of Walsh (2010), "Monetary
# Theory and Policy".
# Data: FRED series GDPC1 (Bureau of Economic Analysis), and quarterly averages of the monthly
# series BOGAMBSL, M1SL and M2SL (Federal Reserve Board). BOGAMBSL is seasonally adjusted and
# adjusted for changes in reserve requirements; the current series of the base is not.

include("dynamic_correlations.jl")

function build_figure()
    return plot_dynamic_correlations([
        (label = rich("M", subscript("0")), data = detrended_log(load_quarterly("BOGAMBSL")),
         color = :black, linestyle = :solid),
        (label = "M1", data = detrended_log(load_quarterly("M1SL")),
         color = :blue, linestyle = :dash),
        (label = "M2", data = detrended_log(load_quarterly("M2SL")),
         color = :red, linestyle = :dashdot),
    ])
end
