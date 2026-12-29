# The nine panels that the three impulse response figures of this folder share.

using BookCode, CairoMakie, CSV, DataFrames

"""
    draw_irfs(file; scale = 1) -> Figure

Draw the responses in `results/<file>`, multiplied by `scale`. The solution is linear, so this
gives the responses to a shock of `scale` times the size.
"""
function draw_irfs(file; scale = 1)
    irfs = CSV.read(joinpath(@__DIR__, "results", file), DataFrame)
    return irf_grid([title("Nominal Interest Rate", "R") => scale * irfs.R,
                     title("Output", "Y") => scale * irfs.Y,
                     title("Investment", "I") => scale * irfs.I,
                     title("Consumption", "C") => scale * irfs.C,
                     title("House Price", "q") => scale * irfs.q,
                     title("Housing, Entrepreneurs", "h") => scale * irfs.h,
                     title("Inflation", "π") => scale * irfs.pi,
                     title("Multiplier, Entrepreneurs", "λ") => scale * irfs.lambda,
                     title("Multiplier, Impatient", "λ′′") => scale * irfs.lambda2];
                    xlabel = "Quarters")
end

"A panel title: the name of the variable in words, then its symbol in the chapter."
title(name, symbol) = rich(name, ", ", rich(symbol; font = :bold_italic))
