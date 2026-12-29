# Impulse responses to a contractionary monetary policy shock of 0.29 percentage points in the
# basic model of Iacoviello (2005), in percent. The interest rate and inflation are quarterly
# rates, in percentage points. Used in the chapter on financial frictions.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    irf = responses(IacovielloParameters(), POLICY_SHOCK)
    return irf_grid(["Nominal interest rate (R)" => irf.R, "Output (Y)" => irf.Y,
                     "Inflation (π)" => irf.π, "House price (q)" => irf.q];
                    columns = 2, xlabel = "Quarters")
end
