# Impulse responses of the baseline RBC model to a one-standard-deviation technology shock
# (0.3 percent), over 40 quarters. Used in the chapter on the RBC model. Reads the responses that
# run_rbc_baseline.m writes.

using BookCode, CSV, DataFrames

function build_figure()
    irfs = CSV.read(joinpath(@__DIR__, "results", "irfs.csv"), DataFrame)
    return irf_grid(["Output" => irfs.Y,
                     "Consumption" => irfs.C,
                     "Hours Worked" => irfs.N,
                     "Investment" => irfs.I,
                     "Capital" => irfs.K,
                     "Interest Rate (Annual)" => 4 * irfs.R,  # the model's rate is quarterly
                     "TFP" => irfs.A];
                    xlabel = "Quarters")
end
