# The panels that the four impulse response figures of this folder share, so that the two
# monetary policy rules can be compared panel by panel.

using BookCode, CairoMakie, CSV, DataFrames

"""
    draw_irfs(file; productivity_panel = false) -> Figure

Draw the responses in `results/<file>`, one panel per variable. Productivity is exogenous, so
it has a panel only if `productivity_panel` is true.
"""
function draw_irfs(file; productivity_panel = false)
    irfs = CSV.read(joinpath(@__DIR__, "results", file), DataFrame)
    panels = [title("Output", "Y") => irfs.Y,
              title("Flexible-Price Output", "Y", superscript("f")) => irfs.Y_f,
              title("Output Gap", "ỹ") => irfs.y_gap,
              title("Inflation", "π") => irfs.pi,
              title("Nominal Interest Rate", "i") => irfs.i,
              title("Real Interest Rate", "r") => irfs.r,
              title("Real Marginal Cost", "mc") => irfs.mc,
              title("Hours Worked", "N") => irfs.N,
              title("Price Level", "P") => irfs.P,
              title("Nominal Money", "M") => irfs.M,
              title("Real Money Balances", "m") => irfs.m]
    productivity_panel && push!(panels, title("Productivity", "A") => irfs.A)
    return irf_grid(panels; xlabel = "Quarters")
end

"A panel title: the name of the variable in words, then its symbol in the chapter."
title(name, symbol...) = rich(name, ", ", rich(symbol...; font = :bold_italic))
