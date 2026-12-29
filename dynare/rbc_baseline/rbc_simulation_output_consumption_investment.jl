# Output, consumption and investment in a 200-quarter simulation of the baseline RBC model.
# Used in the chapter on the RBC model. Reads the simulation that run_rbc_baseline.m writes.

using BookCode, CairoMakie, CSV, DataFrames

function build_figure()
    simulation = CSV.read(joinpath(@__DIR__, "results", "simulation.csv"), DataFrame)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "Quarter", ylabel = "Percent Deviation from Steady State")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, simulation.period, simulation.I; color = :gray55, label = "Investment")
    lines!(ax, simulation.period, simulation.Y; color = :blue, label = "Output")
    lines!(ax, simulation.period, simulation.C; color = :red, label = "Consumption")
    Legend(fig[0, 1], ax; orientation = :horizontal, framevisible = false)
    xlims!(ax, 0, 200)
    return fig
end
