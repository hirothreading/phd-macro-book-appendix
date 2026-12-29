# The same VAR as in var_recursive_inflation_first.jl, ordered interest rate, unemployment,
# inflation: the interest rate now reacts to the other two variables only with a lag.
# Used in the section on vector autoregressions. Data: FRED series GDPCTPI, UNRATE and FEDFUNDS.

include("stock_watson.jl")

build_figure() = plot_stock_watson((:funds_rate, :unemployment, :inflation))
