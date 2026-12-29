# The stochastic growth model, solved with gensys. The equations are the log-linear system of the
# chapter "Solving DSGE Models": every variable is a log deviation from the steady state, and K is
# capital at the end of the period, which the chapter calls the capital at the start of the next.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

function growth_model(; σ = 1.0, β = 0.95, δ = 0.1, α = 0.33, ρ = 0.95)
    rk = 1 / β - 1 + δ                                       # marginal product of capital
    K̄ = (rk / α)^(1 / (α - 1))
    C̄ = K̄^α - δ * K̄
    model = GensysModel([:C, :K, :A, :EC, :EA]; shocks = [:EPSILON])
    (; C, K, A, EC, EA) = variables(model)

    equation!(model, C - EC + β * rk / σ * ((α - 1) * K + EA))       # Euler equation
    equation!(model, K - K̄^(α - 1) * A + C̄ / K̄ * C; lagged = K / β) # resource constraint
    equation!(model, A; lagged = ρ * A, shock = :EPSILON => 1)       # technology
    expectation!(model, EC, C)                                       # EC is EₜCₜ₊₁
    expectation!(model, EA, A)                                       # EA is EₜAₜ₊₁
    return model
end

"""
The files of `results/`: the responses to a one percent technology shock in period 0, over
periods 0 to 20, in percent deviations from the steady state. `K` is capital at the start of the
period.
"""
function results()
    irfs = impulse_responses(solve(growth_model()), :EPSILON; periods = 21)
    irfs.K = [0.0; irfs.K[1:end-1]]
    return ["irfs.csv" => irfs[:, [:period, :C, :K, :A]]]
end
