# What the figures of this folder share: reading the results of run_defk_liquidity.m, and
# drawing panels that compare two paths.

using BookCode, CairoMakie, CSV, DataFrames

"The figures show the quarter of the shock, quarter 0, and the 15 quarters after it."
const LAST_QUARTER = 15

"""
    read_responses(file) -> DataFrame

The responses in `results/<file>`, one row per quarter up to `LAST_QUARTER`.
"""
function read_responses(file)
    responses = CSV.read(joinpath(@__DIR__, "results", file), DataFrame)
    return filter(:quarter => <=(LAST_QUARTER), responses)
end

"The steady-state value of a variable of the model, in levels."
function steady_state(name)
    values = CSV.read(joinpath(@__DIR__, "results", "steady_state.csv"), DataFrame)
    return only(values.value[values.variable .== name])
end

"The steady-state interest rate, nominal and real, in annual percent. Inflation is zero."
steady_state_rate() = 400 * (steady_state("R") - 1)

"""
    compare_responses!(position, title, solid, dashed; ylabel, reference = 0) -> Axis

Draw one variable under two scenarios, as `label => values` pairs, with a thin line at its
steady-state value `reference`.
"""
function compare_responses!(position, title, solid::Pair, dashed::Pair;
                            ylabel = "Percent", reference = 0)
    ax = Axis(position; title, ylabel, xlabel = "Quarters")
    hlines!(ax, reference; color = :black, linestyle = :dot, linewidth = 1)
    quarters = 0:length(last(solid))-1
    lines!(ax, quarters, last(solid); color = :blue, label = first(solid))
    lines!(ax, quarters, last(dashed); color = :red, linestyle = :dash, label = first(dashed))
    return ax
end

"Draw the legend of `ax` below the panels of `fig`."
legend_below!(fig, ax) =
    Legend(fig[end+1, :], ax; orientation = :horizontal, framevisible = false)
