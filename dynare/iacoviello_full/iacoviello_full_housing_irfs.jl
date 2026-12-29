# Impulse responses to a housing preference shock in the extended model of Iacoviello (2005),
# over 40 quarters. Used in the chapter on financial frictions. Reads the responses that
# run_iacoviello_full.m writes.
#
# The shock is one third of the estimated 24.89 percent, so 8.3 percent. At the estimated size
# the multiplier λ would fall by 273 percent. It would be negative, although the solution
# assumes that the borrowing constraint binds, which needs a positive multiplier.

include("irf_panels.jl")

const SHARE_OF_ESTIMATED_SHOCK = 1 / 3

build_figure() = draw_irfs("housing_irfs.csv"; scale = SHARE_OF_ESTIMATED_SHOCK)
