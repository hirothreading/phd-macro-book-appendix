# The responses to the liquidity shock when the nominal interest rate may be negative, with and
# without government purchases of private equity. Used in the chapter on financial crises. Reads
# the responses that run_defk_liquidity.m writes.

include("responses.jl")

function build_figure()
    with, without = read_responses("no_bound.csv"), read_responses("no_bound_no_purchases.csv")
    compare!(position, title, name; options...) =
        compare_responses!(position, title, "With purchases" => with[!, name],
                           "Without purchases" => without[!, name]; options...)
    rate = (ylabel = "Annual percent", reference = steady_state_rate())
    set_theme!(textbook_theme())
    fig = Figure(; size = (800, 300))
    ax = compare!(fig[1, 1], "Output", :Y)
    compare!(fig[1, 2], "Nominal Interest Rate", :R; rate...)
    compare!(fig[1, 3], "Real Interest Rate", :real_rate; rate...)
    legend_below!(fig, ax)
    return fig
end
