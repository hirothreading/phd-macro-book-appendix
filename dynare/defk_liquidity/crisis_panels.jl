# The panels that set the model beside the data for 2008Q3 to 2012Q3.

include("responses.jl")
include("crisis_data.jl")

"""
    crisis_panel!(position, title, model; data = nothing, steady = 0, ylabel) -> Axis

Draw the path of a variable in the model, and in the data if there are any. The model is in its
steady state, `steady`, in 2008Q3, and the shock arrives in 2008Q4.
"""
function crisis_panel!(position, title, model; data = nothing, steady = 0, ylabel = "Percent")
    ticks = 0:4:LAST_QUARTER+1
    ax = Axis(position; title, ylabel, xticks = (ticks, ["$(2008 + t ÷ 4)Q3" for t in ticks]))
    hlines!(ax, steady; color = :black, linestyle = :dot, linewidth = 1)
    isnothing(data) || scatterlines!(ax, 0:length(data)-1, data; color = :black, linewidth = 1,
                                     markersize = 5, label = "Data")
    lines!(ax, 0:length(model), [steady; model]; color = :blue, linewidth = 2, label = "Model")
    return ax
end
