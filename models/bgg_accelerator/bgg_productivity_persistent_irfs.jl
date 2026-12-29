# Impulse responses to a 1 percent rise in productivity that dies out (ρa = 0.95) in the BGG model,
# with and without the financial accelerator. Used in the chapter on financial frictions.

include("model.jl")
include("plots.jl")

build_figure() = accelerator_grid(:productivity; ρa = 0.95)
