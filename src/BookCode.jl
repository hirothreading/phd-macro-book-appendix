"""
    BookCode

Shared functions for the figures and tables of the textbook: cached FRED data,
filters, plot styling and LaTeX tables.
"""
module BookCode

using CSV
using CairoMakie
using DataFrames
using Dates
using Downloads
using JSON3
using LinearAlgebra

include("missing_data.jl")
include("fred.jl")
include("filters.jl")
include("plotting.jl")
include("tables.jl")
include("blanchard_kahn.jl")
include("linear_re.jl")
include("irf_plots.jl")

export require_file
export download_fred, load_fred, quarterly_average
export hp_filter, loglinear_trend
export textbook_theme, decimal_year, recession_bars!, save_figure
export latex_tabular, save_table
export determinacy, blanchard_kahn
export LinearSolution, solve_linear_re, eliminate_static
export impulse_responses, simulate
export irf_grid

end
