# Impulse responses to a rise in the net worth of entrepreneurs of 1 percent in the BGG model,
# with and without the financial accelerator. Used in the chapter on financial frictions.

include("model.jl")
include("plots.jl")

build_figure() = accelerator_grid(:net_worth)
