# US core CPI inflation and the median forecast of it made one quarter earlier in the Survey of
# Professional Forecasters, 2007Q2 to 2026Q3, with NBER recessions shaded. Inflation is the
# annualised change of the quarterly average of the index from the quarter before, as first
# published. The gap is 2025Q4 and 2026Q1: the index for October 2025 was not published.
# Used in the chapter on the effective lower bound. Data: Federal Reserve Bank of Philadelphia,
# Survey of Professional Forecasters and Real-Time Data Set for Macroeconomists, and FRED series
# USREC.

include("spf.jl")

function build_figure()
    data = quarter_ahead_forecasts(:core_cpi_inflation_next_quarter, :core_cpi_inflation)
    return plot_quarter_ahead(data; label = "Core CPI inflation, first release",
                              yticks = -2:2:10, ylimits = (-2.5, 9.5))
end
