# The responses to the liquidity shock with sticky and with flexible prices and wages, when the
# government buys no equity. The zero lower bound holds with sticky prices only. With flexible
# prices it is left out, so that the dashed lines are the natural rate and natural output. Used in
# the chapter on financial crises. Reads the responses that run_defk_liquidity.m writes.

include("responses.jl")

function build_figure()
    sticky, flexible = read_responses("no_purchases.csv"), read_responses("flexible_no_purchases.csv")
    compare!(position, title, name; options...) =
        compare_responses!(position, title, "Sticky prices and wages" => sticky[!, name],
                           "Flexible prices and wages" => flexible[!, name]; options...)
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 520))
    ax = compare!(fig[1, 1], "Output", :Y)
    compare!(fig[1, 2], "Investment", :I)
    compare!(fig[2, 1], "Consumption", :C)
    compare!(fig[2, 2], "Real Interest Rate", :real_rate; ylabel = "Annual percent",
             reference = steady_state_rate())
    legend_below!(fig, ax)
    return fig
end
