# Impulse responses of US inflation, unemployment and the federal funds rate from the recursive
# VAR of Stock and Watson (2001), ordered inflation, unemployment, interest rate. Quarterly,
# 1960Q1 to 2000Q4, four lags. Rows are shocks of one standard deviation and columns are
# responses, in percentage points. The bands are one standard error on each side.
# Used in the section on vector autoregressions. Data: FRED series GDPCTPI, UNRATE and FEDFUNDS.

include("stock_watson.jl")

build_figure() = plot_stock_watson((:inflation, :unemployment, :funds_rate))
