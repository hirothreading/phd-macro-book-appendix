# What government purchases of private equity add to output and inflation after the liquidity
# shock: the response with purchases less the response without them, for the baseline shock (zero
# lower bound binding for 6 quarters) and for a more persistent one (20 quarters). Used in the
# chapter on financial crises. Reads the responses that run_defk_liquidity.m writes.

include("responses.jl")

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 340))
    panels = [gain_panel!(fig[1, 1], "Baseline", "baseline.csv", "no_purchases.csv"),
              gain_panel!(fig[1, 2], "Crisis Lasting 20 Quarters", "long_crisis.csv",
                          "long_crisis_no_purchases.csv")]
    linkyaxes!(panels...)
    legend_below!(fig, first(panels))
    return fig
end

function gain_panel!(position, title, with, without)
    with, without = read_responses(with), read_responses(without)
    return compare_responses!(position, title, "Output (percent)" => with.Y - without.Y,
                              "Inflation (annual percentage points)" => with.Pi - without.Pi;
                              ylabel = "Gain over no purchases")
end
