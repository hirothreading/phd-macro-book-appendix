# Impulse responses of US productivity, output and hours to a non-technology shock of one standard
# deviation, in percent, from the same VAR as in var_long_run_technology_shock.jl.
# Used in the section on vector autoregressions. Data: FRED series GDPC1 and HOANBS.

include("gali.jl")

build_figure() = plot_gali(:nontechnology)
