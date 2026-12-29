# Quarterly output growth in a 200-quarter simulation of the baseline RBC model when
# technology shocks are not persistent (rho = 0). Used in the chapter on the RBC model. Reads the
# simulation that run_rbc_baseline.m writes.

using BookCode, CairoMakie, CSV, DataFrames

function build_figure()
    simulation = CSV.read(joinpath(@__DIR__, "results", "simulation_iid_tfp.csv"), DataFrame)
    # Y is the percent deviation from a constant steady state, so its change is output growth.
    growth = diff(simulation.Y)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "Quarter", ylabel = "Output Growth (Percent per Quarter)")
    hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
    lines!(ax, simulation.period[2:end], growth; color = :blue)
    xlims!(ax, 0, 200)
    return fig
end
