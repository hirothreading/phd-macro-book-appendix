# Impulse responses to a one percent investment-specific technology shock in the RBC model
# with neutral and investment-specific technology shocks, over 40 quarters. Used in the chapter on
# real dynamics in the RBC model. Reads the responses that run_rbc_investment_shocks.m writes.

using BookCode, CSV, DataFrames

function build_figure()
    irfs = CSV.read(joinpath(@__DIR__, "results", "irfs_investment_specific.csv"), DataFrame)
    return irf_grid(["Consumption" => irfs.c,
                     "Hours Worked" => irfs.l,
                     "Output" => irfs.y,
                     "Investment" => irfs.i,
                     "Capital" => irfs.k,
                     "Investment-Specific Technology" => irfs.zeta];
                    xlabel = "Quarters")
end
