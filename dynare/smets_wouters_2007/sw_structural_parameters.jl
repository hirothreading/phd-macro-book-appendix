# Priors and posterior estimates of the 19 structural parameters in the model of Smets and
# Wouters (2007): the mode and the mean in the paper (Table 1A) beside our mode, mean and 5 to 95
# percent interval. Reads the estimates that run_smets_wouters_2007.m writes.

include("estimates_table.jl")

const SYMBOLS = ["varphi" => "\\varphi", "sigma_c" => "\\sigma_{c}", "lambda" => "\\lambda",
                 "xi_w" => "\\xi_{w}", "sigma_l" => "\\sigma_{l}", "xi_p" => "\\xi_{p}",
                 "iota_w" => "\\iota_{w}", "iota_p" => "\\iota_{p}", "psi" => "\\psi",
                 "Phi_p" => "\\Phi_{p}", "R_pi" => "R_{\\pi}", "rho" => "\\rho",
                 "R_y" => "R_{y}", "R_dy" => "R_{\\Delta y}", "pi_bar" => "\\bar{\\pi}",
                 "beta_rate" => "100(\\beta^{-1}-1)", "l_bar" => "\\bar{l}",
                 "gamma_bar" => "\\bar{\\gamma}", "alpha" => "\\alpha"]

build_table() = estimates_table(SYMBOLS)
