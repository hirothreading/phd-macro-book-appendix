# Response of the multiplier on the entrepreneurs' borrowing constraint to a contractionary
# monetary policy shock of 0.29 percentage points in the basic model of Iacoviello (2005), in
# percent deviations from the steady state. Used in the chapter on financial frictions.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    irf = responses(IacovielloParameters(), POLICY_SHOCK)
    return irf_grid(["Multiplier (λ)" => irf.λ]; columns = 1, xlabel = "Quarters")
end
