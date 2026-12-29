# Responses of the price markup and the wage markup to a one percent technology shock and to a
# contractionary interest rate shock of 0.25 percentage points, when prices and wages are
# sticky, when only prices are, and when only wages are. In percent deviations from the steady
# state. Used in the chapter on labour market rigidities.

include("model.jl")
include("plots.jl")

function build_figure()
    technology = [responses(p, :a, TECHNOLOGY_SHOCK_SD) for (_, p) in REGIMES]
    monetary = [responses(p, :z, INTEREST_RATE_SHOCK_SD) for (_, p) in REGIMES]
    paths(irfs, name) = [irf[name] for irf in irfs]
    return regime_grid(["Price markup, technology shock" => paths(technology, :μp),
                        "Wage markup, technology shock" => paths(technology, :μw),
                        "Price markup, interest rate shock" => paths(monetary, :μp),
                        "Wage markup, interest rate shock" => paths(monetary, :μw)];
                       columns = 2)
end
