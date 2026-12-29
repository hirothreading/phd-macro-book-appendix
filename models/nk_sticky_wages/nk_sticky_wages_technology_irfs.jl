# Impulse responses to a one percent technology shock in the New Keynesian model with sticky
# prices and sticky wages, in percent. Inflation and the interest rates are quarterly rates, in
# percentage points. Used in the chapter on labour market rigidities.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    irf = responses(StickyWageParameters(), :a, TECHNOLOGY_SHOCK_SD)
    return irf_grid(["Technology" => irf.a, "Output" => irf.y, "Hours" => irf.n,
                     "Nominal interest rate" => irf.i, "Inflation" => irf.π,
                     "Real wage" => irf.w, "Real interest rate" => irf.r])
end
