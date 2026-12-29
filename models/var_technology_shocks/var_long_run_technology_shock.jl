# Impulse responses of US productivity, output and hours to a positive technology shock of one
# standard deviation, in percent, from the VAR of Galí (1999), identified by the restriction that
# only this shock affects productivity in the long run. Quarterly, 1948Q1 to 1994Q4, four lags.
# The bands are two standard errors on each side.
# Used in the section on vector autoregressions. Data: FRED series GDPC1 and HOANBS.

include("gali.jl")

build_figure() = plot_gali(:technology)
