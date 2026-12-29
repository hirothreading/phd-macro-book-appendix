# Cumulative response of output to a contractionary monetary policy shock of 0.29 percentage
# points in the basic model of Iacoviello (2005): the sum of the percent deviations from the
# steady state up to each quarter. Used in the chapter on financial frictions.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    irf = responses(IacovielloParameters(), POLICY_SHOCK)
    return irf_grid(["Cumulative output (Y)" => cumsum(irf.Y)];
                    columns = 1, xlabel = "Quarters", ylabel = "Percent, cumulated")
end
