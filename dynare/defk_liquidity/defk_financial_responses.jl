# The convenience yield and the nominal value of capital after the liquidity shock, in the model
# with government purchases of equity and the zero lower bound. The value of capital is also
# shown in US data from 2008Q3. The authors' series of the convenience yield comes from
# proprietary bond data, so that panel shows the model only. Used in the chapter on financial
# crises. Reads the responses that run_defk_liquidity.m writes; crisis_data.jl describes the data.

include("crisis_panels.jl")

function build_figure()
    model = read_responses("baseline.csv")
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 300), figure_padding = (10, 25, 10, 10))
    crisis_panel!(fig[1, 1], "Convenience Yield", model.convenience_yield;
                  ylabel = "Annual basis points, from steady state")
    ax = crisis_panel!(fig[1, 2], "Nominal Value of Capital", model.value_of_capital;
                       data = crisis_value_of_capital())
    axislegend(ax; position = :rt, framevisible = false)
    return fig
end
