# Impulse responses of the quantities to a disaster in the business cycle model with disaster risk,
# for disasters that destroy capital and TFP, only capital, and only TFP. Used in the chapter on
# asset prices.

include("model.jl")
include("plots.jl")

function build_figure()
    cases = ["Capital and TFP" => DisasterParameters(),
             "Only capital" => DisasterParameters(b_tfp = 0),
             "Only TFP" => DisasterParameters(b_k = 0)]
    set_theme!(textbook_theme())
    fig = Figure(; size = (780, 360))
    axes = map(enumerate(cases)) do (column, (title, parameters))
        ax = Axis(fig[1, column]; title, xlabel = "Quarters", ylabel = column == 1 ? "Percent" : "",
                  yticks = -100:20:60)
        response_lines!(ax, responses(parameters, :disaster), QUANTITIES)
        ax
    end
    linkyaxes!(axes...)
    Legend(fig[2, 1:3], axes[1]; orientation = :horizontal, framevisible = false)
    return fig
end
