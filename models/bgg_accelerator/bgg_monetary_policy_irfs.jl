# Impulse responses to a cut in the policy rate of 25 basis points (annual rate) in the BGG model,
# with and without the financial accelerator. Used in the chapter on financial frictions.

include("model.jl")
include("plots.jl")

build_figure() = accelerator_grid(:monetary_policy)
