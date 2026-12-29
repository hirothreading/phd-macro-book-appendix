# The deterministic growth model, solved with gensys. The equations are the log-linear system of
# the chapter "Solving DSGE Models": C and K are log deviations from the steady state, and K is
# capital at the end of the period, which the chapter calls the capital at the start of the next.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

"The steady state: the marginal product of capital `rk`, capital `K` and consumption `C`."
function steady_state(; β, α, δ)
    rk = 1 / β - 1 + δ
    K = (rk / α)^(1 / (α - 1))
    return (; rk, K, C = K^α - δ * K)
end

const PARAMETERS = (σ = 1.0, β = 0.95, δ = 0.1, α = 0.33)

function growth_model(; σ, β, δ, α)
    steady = steady_state(; β, α, δ)
    model = GensysModel([:C, :K, :EC])
    (; C, K, EC) = variables(model)

    equation!(model, C - EC + β * (α - 1) * steady.rk / σ * K)              # Euler equation
    equation!(model, K + steady.C / steady.K * C; lagged = K / β)                  # resource constraint
    expectation!(model, EC, C)                                       # EC is EₜCₜ₊₁
    return model
end

"""
The files of `results/`: the saddle path from 0.25 and from 1.75 times the steady-state capital
stock, over periods 0 to 40. `K` is capital at the start of the period after period `period`, so
that row 0 has the initial stock, and `C` is consumption in that period. Both are in levels.
"""
function results()
    (; β, α, δ) = PARAMETERS
    solution = solve(growth_model(; PARAMETERS...))
    steady = steady_state(; β, α, δ)
    function saddle_path(start)
        path = simulate(solution, zeros(41, 0); initial = [:K => start - 1])
        K = [start - 1; path.K[1:40]]
        return DataFrame(period = 0:40, K = steady.K * (1 .+ K), C = steady.C * (1 .+ path.C))
    end
    return ["saddle_path_from_below.csv" => saddle_path(0.25),
            "saddle_path_from_above.csv" => saddle_path(1.75)]
end
