# Priors and posterior estimates of the 17 parameters of the shock processes in the model of
# Smets and Wouters (2007): the mode and the mean in the paper (Table 1B) beside our mode, mean
# and 5 to 95 percent interval. Reads the estimates that run_smets_wouters_2007.m writes.

include("estimates_table.jl")

const SYMBOLS = ["eta_a" => "\\sigma_{a}", "eta_b" => "\\sigma_{b}", "eta_g" => "\\sigma_{g}",
                 "eta_i" => "\\sigma_{I}", "eta_r" => "\\sigma_{r}", "eta_p" => "\\sigma_{p}",
                 "eta_w" => "\\sigma_{w}", "rho_a" => "\\rho_{a}", "rho_b" => "\\rho_{b}",
                 "rho_g" => "\\rho_{g}", "rho_I" => "\\rho_{I}", "rho_r" => "\\rho_{r}",
                 "rho_p" => "\\rho_{p}", "rho_w" => "\\rho_{w}", "mu_ma_p" => "\\mu_{p}",
                 "mu_ma_w" => "\\mu_{w}", "rho_ga" => "\\rho_{ga}"]

build_table() = estimates_table(SYMBOLS)
