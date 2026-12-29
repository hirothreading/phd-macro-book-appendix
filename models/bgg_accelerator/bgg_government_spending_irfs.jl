# Impulse responses to a rise in government spending of 1 percent in the BGG model,
# with and without the financial accelerator. Used in the chapter on financial frictions.

include("model.jl")
include("plots.jl")

build_figure() = accelerator_grid(:government_spending)
