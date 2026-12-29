# Impulse responses of the quantities to a doubling of the disaster probability in the business
# cycle model with disaster risk. No disaster happens. Used in the chapter on asset prices.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    irf = responses(DisasterParameters(), :probability)
    since_shock = QUARTERS .>= 0
    return irf_grid(["Disaster probability" => irf.p[since_shock],
                     "Investment" => irf.I[since_shock],
                     "Capital" => irf.K[since_shock],
                     "Output" => irf.Y[since_shock],
                     "Consumption" => irf.C[since_shock],
                     "Hours" => irf.N[since_shock]]; xlabel = "Quarters")
end
