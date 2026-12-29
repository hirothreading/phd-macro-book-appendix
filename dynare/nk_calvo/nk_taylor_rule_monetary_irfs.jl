# Impulse responses to a monetary policy shock of 0.25 percentage points (one percentage point
# at an annual rate) in the New Keynesian model with Calvo pricing and a Taylor rule, over 20
# quarters. Used in the chapter on the New Keynesian model. Reads the responses that run_nk_calvo.m
# writes.

include("irf_panels.jl")

build_figure() = draw_irfs("taylor_rule_monetary_irfs.csv")
