# Business cycle moments of the RBC model with log utility in consumption and leisure: the
# "RBC Model Moments" panel of the table of model and data moments in the chapter on the RBC model.
# Reads the moments that run_rbc_log_leisure.m writes.

using BookCode, CSV, DataFrames, Printf

const SERIES = ["Y" => "Output", "C" => "Consumption", "I" => "Investment", "N" => "Hours",
                "PROD" => "Productivity", "W" => "Wage", "RF" => "Interest Rate", "A" => "TFP"]

const HEADER = ["Series", "SD", "Rel.SD", "Corr w/ \$Y_t\$", "Autocorr",
                "Corr w/ \$Y_{t-4}\$", "Corr w/ \$Y_{t+4}\$"]

function build_table()
    moments = CSV.read(joinpath(@__DIR__, "results", "moments.csv"), DataFrame)
    rows = map(SERIES) do (variable, name)
        m = only(eachrow(filter(:variable => ==(variable), moments)))
        # The interest rate varies so little that three decimals would show 0.000.
        sd = m.sd < 0.001 ? @sprintf("%.4f", m.sd) : @sprintf("%.3f", m.sd)
        others = [m.relative_sd, m.corr_output, m.autocorrelation,
                  m.corr_output_lag4, m.corr_output_lead4]
        return [name; sd; [@sprintf("%.2f", x) for x in others]]
    end
    return latex_tabular(HEADER, rows)
end
