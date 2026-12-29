# How long the interest rate stays at zero under optimal policy with commitment, by the degree of
# discounting: for the same shock, and for a shock that is larger the more people discount, so that
# the recession under discretion stays the same. Below, the paths for the same shock.
# Used in the chapter on the effective lower bound.

using BookCode, CairoMakie

include("../elb_two_state/commitment.jl")   # the two-state model, with discounting

const DEGREES = 0:0.05:0.5                  # of discounting, for the same shock
const SMALL_DEGREES = 0:0.025:0.2           # for the same recession, which needs very large shocks
const WHERE = [(α = a -> (a, 0.0), color = :purple, marker = :circle, label = L"In the DISE only, $\alpha_1$"),
               (α = a -> (0.0, a), color = :darkgreen, marker = :utriangle, label = L"In the NKPC only, $\alpha_2$"),
               (α = a -> (a, a), color = :red, marker = :rect, label = L"In both, $\alpha_1=\alpha_2$")]
const PATHS = [(degree = 0.0, color = :blue, linestyle = :solid), (degree = 0.2, color = :red, linestyle = :dash),
               (degree = 0.4, color = :red, linestyle = :solid)]
const FINAL_DATE = 100                      # the crisis is longer with a probability of 0.00003

model(α₁, α₂; r_L = TwoStateModel().r_L) = TwoStateModel(; α₁, α₂, r_L)

expected_duration_after(m) = expected_extra_periods(commitment_plan(m; final_date = FINAL_DATE))

"The real rate at which the output gap under discretion is the same as without discounting."
function same_recession_rate(α₁, α₂)
    m = TwoStateModel()
    return m.r_L * discretion(m).x[1] / discretion(model(α₁, α₂)).x[1]
end

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(; size = (700, 580))

    ax = Axis(fig[1, 1]; title = "Time at Zero after the Crisis, Same Shock", ylabel = "Expected quarters",
              xlabel = "Degree of discounting")
    for (; α, color, marker, label) in WHERE
        scatterlines!(ax, DEGREES, [expected_duration_after(model(α(a)...)) for a in DEGREES];
                      color, marker, markersize = 7, label)
    end
    ylims!(ax, 0, 4)
    axislegend(ax; position = :lb, framevisible = false)

    ax = Axis(fig[1, 2]; title = "Time at Zero after the Crisis, Same Recession", ylabel = "Expected quarters",
              xlabel = L"Degree of discounting, $\alpha_1=\alpha_2$")
    rates = [same_recession_rate(a, a) for a in SMALL_DEGREES]
    scatterlines!(ax, SMALL_DEGREES, [expected_duration_after(model(a, a; r_L)) for (a, r_L) in zip(SMALL_DEGREES, rates)];
                  color = :red, marker = :rect, markersize = 7, label = "With discounting")
    scatterlines!(ax, SMALL_DEGREES, [expected_duration_after(model(0.0, 0.0; r_L)) for r_L in rates];
                  color = :blue, linestyle = :dash, markersize = 7, label = "Same shocks, no discounting")
    ylims!(ax, 0, 25)
    axislegend(ax; position = :rb, framevisible = false)

    # One crisis of ten quarters, the expected length
    crisis, periods = 10, 22
    t = 0:periods-1
    paths = [realised_path(commitment_plan(model(p.degree, p.degree); final_date = FINAL_DATE), crisis; periods) for p in PATHS]
    for (column, name, scale, title, ylabel) in ((1, :i, 400, "Interest Rate, Same Shock", "Percent per year"),
                                                 (2, :x, 100, "Output Gap, Same Shock", "Percent"))
        ax = Axis(fig[2, column]; title, ylabel, xlabel = "Quarters", xticks = 0:5:periods)
        vspan!(ax, -0.5, crisis - 0.5; color = :gray92)
        name == :x && hlines!(ax, 0; color = :black, linestyle = :dot, linewidth = 1)
        for (p, path) in zip(PATHS, paths)
            label = p.degree == 0 ? "No discounting" : L"$\alpha_1=\alpha_2=%$(p.degree)$"
            lines!(ax, t, scale * path[name]; color = p.color, linestyle = p.linestyle, linewidth = 2, label)
        end
        xlims!(ax, -0.5, periods - 1)
        column == 1 && Legend(fig[3, 1:2], ax; orientation = :horizontal, framevisible = false)
    end
    return fig
end
