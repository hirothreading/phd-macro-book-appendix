# Output, inflation, the nominal interest rate, consumption and investment after the liquidity
# shock, in the model with government purchases of equity and the zero lower bound, and in US
# data from 2008Q3. Used in the chapter on financial crises. Reads the responses that
# run_defk_liquidity.m writes; crisis_data.jl describes the data.

include("crisis_panels.jl")

function build_figure()
    model, data = read_responses("baseline.csv"), crisis_macro_data()
    set_theme!(textbook_theme())
    fig = Figure(; size = (800, 480), figure_padding = (10, 25, 10, 10))
    ax = crisis_panel!(fig[1, 1], "Output", model.Y; data = data.output)
    crisis_panel!(fig[1, 2], "Consumption", model.C; data = data.consumption, ylabel = "")
    crisis_panel!(fig[1, 3], "Investment", model.I; data = data.investment, ylabel = "")
    crisis_panel!(fig[2, 1], "Inflation, less its Target", model.Pi; data = data.inflation .- 2,
                  ylabel = "Annual percentage points")
    crisis_panel!(fig[2, 2], "Nominal Interest Rate", model.R; data = data.funds_rate,
                  steady = steady_state_rate(), ylabel = "Annual percent")
    Legend(fig[2, 3], ax; framevisible = false, tellwidth = false)
    return fig
end
