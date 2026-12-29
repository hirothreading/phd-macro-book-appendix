# Dynamic correlations of US real GDP in quarter t with interest rates and the GDP deflator in
# quarter t+j, quarterly, 1967Q1 to 2008Q2 and 1984Q1 to 2008Q2. GDP and the deflator are logs,
# as deviations from an HP trend (λ = 1600) estimated on 1967Q1 to 2008Q2. The interest rates
# are not detrended.
# Used in the chapter on the monetary DSGE model. Follows the sample of Walsh (2010), "Monetary
# Theory and Policy".
# Data: FRED series GDPC1 and GDPDEF (Bureau of Economic Analysis), and quarterly averages of
# the monthly series FEDFUNDS, GS1 and GS10 (Federal Reserve Board).

include("dynamic_correlations.jl")

function build_figure()
    deflator = load_fred("GDPDEF"; first_date = FIRST_DATE, last_date = LAST_DATE)
    return plot_dynamic_correlations([
        (label = "Federal funds rate", data = load_quarterly("FEDFUNDS"),
         color = :black, linestyle = :solid),
        (label = "1-year government bond rate", data = load_quarterly("GS1"),
         color = :blue, linestyle = :dash),
        (label = "10-year government bond rate", data = load_quarterly("GS10"),
         color = :darkorange, linestyle = :solid),
        (label = "GDP deflator", data = detrended_log(deflator),
         color = :red, linestyle = :dashdot),
    ])
end
