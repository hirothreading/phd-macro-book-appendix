# Responses of the output gap, inflation and the price level to a persistent cost-push shock
# of one percent (ρ_u = 0.8), under optimal discretionary policy and optimal policy under
# commitment. Used in the chapter on optimal monetary policy.

include("plot_responses.jl")

build_figure() = plot_responses(0.8)
