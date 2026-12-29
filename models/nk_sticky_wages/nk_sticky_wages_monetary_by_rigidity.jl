# Impulse responses to a contractionary interest rate shock of 0.25 percentage points when
# prices and wages are sticky, when only prices are, and when only wages are, in percent.
# Inflation and the interest rates are quarterly rates, in percentage points. Used in the chapter
# on labour market rigidities.

include("model.jl")
include("plots.jl")

function build_figure()
    irfs = [responses(p, :z, INTEREST_RATE_SHOCK_SD) for (_, p) in REGIMES]
    paths(name) = [irf[name] for irf in irfs]
    return regime_grid(["Output" => paths(:y), "Hours" => paths(:n),
                        "Nominal interest rate" => paths(:i), "Inflation" => paths(:π),
                        "Real wage" => paths(:w), "Real interest rate" => paths(:r)])
end
