# The baseline real business cycle model, solved with gensys. The equations are the log-linear
# system of the chapter on the real business cycle model: every variable is a percentage
# deviation from the steady state, and K is capital at the end of the period.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:Y, :C, :N, :I, :K, :R, :A]

function rbc_model(; β = 0.985, α = 0.3, δ = 0.015, σ = 4, ρ = 0.85, sd = 0.3)
    s = α * δ / (1 / β + δ - 1)                              # investment share of output
    model = GensysModel([VARIABLES; :EC; :ER]; shocks = [:EPS_A])
    (; Y, C, N, I, K, R, A, EC, ER) = variables(model)

    equation!(model, Y - (1 - s) * C - s * I)                        # resource constraint
    equation!(model, Y - A - (1 - α) * N; lagged = α * K)            # production
    equation!(model, K - δ * I; lagged = (1 - δ) * K)                # capital
    equation!(model, R - (1 - β * (1 - δ)) * Y; lagged = -(1 - β * (1 - δ)) * K)   # return on capital
    equation!(model, C - EC + ER / σ)                                # Euler equation
    equation!(model, N - Y + σ * C)                                  # labour supply
    equation!(model, A; lagged = ρ * A, shock = :EPS_A => sd)        # technology
    expectation!(model, EC, C)                                       # EC is EₜCₜ₊₁
    expectation!(model, ER, R)                                       # ER is EₜRₜ₊₁
    return model
end

"""
The shocks of a saved simulation, in standard deviations. The simulations use the random
draws of the Dynare version of this model, so that the two can be compared.
"""
function dynare_draws()
    file = joinpath(@__DIR__, "..", "..", "dynare", "rbc_baseline", "results", "simulation.csv")
    return CSV.read(file, DataFrame).EPS_A
end

"The files of `results/`: the responses to a technology shock and two simulations."
function results()
    solution = solve(rbc_model())
    ε = dynare_draws()
    simulation(solution) = insertcols!(simulate(solution, ε)[:, [:period; VARIABLES]], :EPS_A => ε)
    return ["irfs.csv" => impulse_responses(solution, :EPS_A)[:, [:period; VARIABLES]],
            "simulation.csv" => simulation(solution),
            "simulation_iid_tfp.csv" => simulation(solve(rbc_model(ρ = 0)))]
end
