# Impulse responses to a monetary policy shock of 0.29 percent (quarterly) in the extended
# model of Iacoviello (2005), over 40 quarters. Used in the chapter on financial frictions. Reads
# the responses that run_iacoviello_full.m writes.

include("irf_panels.jl")

build_figure() = draw_irfs("monetary_irfs.csv")
