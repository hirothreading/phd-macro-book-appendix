# Impulse responses to a one-period productivity shock of 0.0001 percent in the simple model of
# Kiyotaki and Moore (1997), linearised, in percent deviations from the steady state. Land is
# the land chosen in the period, which produces output in the next one. Used in the chapter on
# financial frictions.

using BookCode, CairoMakie

include("model.jl")

function build_figure()
    irf = responses(KiyotakiMooreParameters(), PRODUCTIVITY_SHOCK)
    return irf_grid(["Farmers' land (k)" => irf.k, "Gatherers' land (k′)" => irf.k′,
                     "Output (Y)" => irf.Y, "Price of land (q)" => irf.q,
                     "Multiplier (μ)" => irf.μ])
end
