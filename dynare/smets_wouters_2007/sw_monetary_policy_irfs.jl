# Responses of output, hours, inflation and the interest rate to a monetary policy shock of one
# standard deviation in the model of Smets and Wouters (2007), over 20 quarters: the posterior
# mean and the 10 to 90 percent posterior interval. Reads the responses that
# run_smets_wouters_2007.m writes.

include("irf_panels.jl")

build_figure() = draw_irfs_with_band("eta_r")
