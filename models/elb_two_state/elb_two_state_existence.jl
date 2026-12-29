# Where a solution exists under optimal discretion with a two-state real rate, in the plane of the
# persistence p and the frequency 1-q of the low state. The two solutions with a negative real rate,
# (ZIR, PIR) and (ZIR, ZIR), exist in the same area. Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("model.jl")

const PANELS = [(p = (0.001, 0.999), frequency = (0.0005, 0.999), title = "All probabilities"),
                (p = (0.8, 0.93), frequency = (0.00005, 0.04), title = "A persistent and rare low state")]
const OTHER_RATES = [(r_L = -0.01 / 4, linestyle = :dot), (r_L = -0.04 / 4, linestyle = :dash)]

"Lowest real rate for which a solution exists, on a grid of p and 1-q."
lowest_rates(p, frequency) = [lowest_real_rate(TwoStateModel(; p, q = 1 - f)) for p in p, f in frequency]

function build_figure()
    m = TwoStateModel()
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 390))
    for (column, panel) in enumerate(PANELS)
        ax = Axis(fig[1, column]; title = panel.title, titlefont = :regular,
                  xlabel = L"Persistence of the low state, $p$",
                  ylabel = column == 1 ? L"Frequency of the low state, $1-q$" : "")
        p, frequency = range(panel.p...; length = 500), range(panel.frequency...; length = 500)
        lowest = lowest_rates(p, frequency)
        heatmap!(ax, p, frequency, lowest .<= m.r_L; colormap = [:white, :gray85], colorrange = (0, 1), rasterize = 4)
        contour!(ax, p, frequency, lowest; levels = [m.r_L], color = :black, linewidth = 1.5)
        for (; r_L, linestyle) in OTHER_RATES
            contour!(ax, p, frequency, lowest; levels = [r_L], color = :blue, linestyle, linewidth = 1.5)
        end
        # The calibration, with an absorbing normal state. The axis starts below zero to show the dot.
        top = round(panel.frequency[2]; digits = 2)
        limits!(ax, round.(panel.p; digits = 2)..., -0.03 * top, top)
        scatter!(ax, m.p, 1 - m.q; color = :black, markersize = 9)
        if column == 1
            text!(ax, 0.3, 0.3; text = "(ZIR, PIR)\nand (ZIR, ZIR)", align = (:center, :center), justification = :center)
            text!(ax, 0.9, 0.75; text = "No\nsolution", align = (:center, :center), justification = :center)
        end
    end
    rate_label(r_L) = replace("Boundary, real rate of $(round(Int, 400 * r_L)) percent", "-" => "−")
    entries = [LineElement(; color = :blue, linestyle = :dot), LineElement(; color = :black),
               LineElement(; color = :blue, linestyle = :dash)]
    labels = rate_label.([OTHER_RATES[1].r_L, m.r_L, OTHER_RATES[2].r_L])
    Legend(fig[2, 1:2], entries, labels; orientation = :horizontal, framevisible = false)
    return fig
end
