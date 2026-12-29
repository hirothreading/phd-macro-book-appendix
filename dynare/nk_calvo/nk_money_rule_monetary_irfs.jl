# Impulse responses to a permanent one percent increase in the money supply in the New
# Keynesian model with Calvo pricing, when nominal money growth is exogenous, over 20 quarters.
# Used in the chapter on the New Keynesian model. Reads the responses that run_nk_calvo.m writes.

include("irf_panels.jl")

build_figure() = draw_irfs("money_rule_monetary_irfs.csv")
