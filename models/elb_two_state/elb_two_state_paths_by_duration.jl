# Optimal policy under commitment for crises of every length from 1 to 20 quarters, in the manner of
# Eggertsson and Woodford (2003, figures 3 and 4). All paths share one line while the crisis lasts and
# leave it when the real rate recovers. Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("commitment.jl")

const HIGHLIGHTED = [(crisis = 5, color = :blue), (crisis = 10, color = :red), (crisis = 15, color = :darkgreen)]

function build_figure(; longest = 20, periods = 28)
    plan = commitment_plan(TwoStateModel())
    paths = [realised_path(plan, n; periods) for n in 1:longest]
    t = 0:periods-1

    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 510))
    # Percent for the output gap and the price level, percent per year for the others
    panels = [("Output Gap", path -> 100 * path.x, "Percent"),
              ("Inflation", path -> 400 * path.π, "Percent per year"),
              ("Price Level, Relative to the Quarter before the Shock", path -> 100 * cumsum(path.π), "Percent"),
              ("Nominal Interest Rate", path -> 400 * path.i, "Percent per year")]
    for (k, (title, values, ylabel)) in enumerate(panels)
        row, column = fldmod1(k, 2)
        ax = Axis(fig[row, column]; title, ylabel, xticks = 0:5:periods, xlabel = row == 2 ? "Quarters" : "")
        hlines!(ax, 0; color = :black, linestyle = :dash, linewidth = 1)
        for (n, path) in enumerate(paths)          # from the last quarter of the crisis on
            lines!(ax, t[n:end], values(path)[n:end]; color = :gray70, linewidth = 0.8)
        end
        for (; crisis, color) in HIGHLIGHTED
            lines!(ax, t[crisis:end], values(paths[crisis])[crisis:end]; color, linewidth = 2)
        end
        lines!(ax, t[1:longest], values(paths[longest])[1:longest]; color = :black, linewidth = 2)
        xlims!(ax, -0.5, periods - 1)
    end
    entries = [LineElement(; color = :black, linewidth = 2);
               [LineElement(; color, linewidth = 2) for (; color) in HIGHLIGHTED];
               LineElement(; color = :gray70, linewidth = 0.8)]
    labels = ["During the crisis"; ["After $(h.crisis) quarters" for h in HIGHLIGHTED]; "After other lengths"]
    Legend(fig[3, 1:2], entries, labels; orientation = :horizontal, framevisible = false)
    return fig
end
