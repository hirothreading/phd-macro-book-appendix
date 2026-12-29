# Impulse responses to a one percent neutral technology shock in the RBC model with neutral
# and investment-specific technology shocks, over 40 quarters. Used in the chapter on real dynamics
# in the RBC model. Reads the responses that run_rbc_investment_shocks.m writes.

using BookCode, CSV, DataFrames

function build_figure()
    irfs = CSV.read(joinpath(@__DIR__, "results", "irfs_neutral.csv"), DataFrame)
    return irf_grid(["Consumption" => irfs.c,
                     "Hours Worked" => irfs.l,
                     "Output" => irfs.y,
                     "Investment" => irfs.i,
                     "Capital" => irfs.k,
                     "Neutral Technology" => irfs.A];
                    xlabel = "Quarters")
end
