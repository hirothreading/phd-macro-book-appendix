# US real GDP growth and the median forecast of it made one quarter earlier in the Survey of
# Professional Forecasters, 2007Q2 to 2026Q3, with NBER recessions shaded. Growth is the annualised
# change from the quarter before, as first published. The axis is cut: growth was -32.9 percent in
# 2020Q2 and 33.1 percent in 2020Q3.
# Used in the chapter on the effective lower bound. Data: Federal Reserve Bank of Philadelphia,
# Survey of Professional Forecasters and Real-Time Data Set for Macroeconomists, and FRED series
# USREC.

include("spf.jl")

const FIRST_DATE = Date(2007, 4, 1)

function build_figure()
    data = quarter_ahead_forecasts(:real_gdp_growth_next_quarter, :real_gdp_growth)
    filter!(:date => >=(FIRST_DATE), data)
    return plot_quarter_ahead(data; label = "Real GDP growth, first release",
                              yticks = -10:5:10, ylimits = (-11, 12))
end
