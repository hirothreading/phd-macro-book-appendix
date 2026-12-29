# Impulse responses to a permanent rise in productivity of 1 percent (ρa = 1) in the BGG model,
# with and without the financial accelerator. Used in the chapter on financial frictions.

include("model.jl")
include("plots.jl")

build_figure() = accelerator_grid(:productivity)
