# Linear rational expectations models in the form that `gensys` of DSGE.jl solves (Sims, 2002):
#
#     Γ₀ xₜ = Γ₁ xₜ₋₁ + Ψ εₜ + Π ηₜ
#
# x holds the variables of the model, ε the shocks and η the expectational errors. An
# expectation is a variable of its own: if EC stands for EₜCₜ₊₁, the model gets the equation
# Cₜ = ECₜ₋₁ + ηₜ, where ηₜ is the error made in forecasting Cₜ one period before. gensys
# finds the errors that keep the solution stable, and returns
#
#     xₜ = G xₜ₋₁ + H εₜ.
#
# A model file writes one equation per line:
#
#     model = GensysModel([:Y, :C, :EC, :A]; shocks = [:EPS_A])
#     (; Y, C, EC, A) = variables(model)
#     equation!(model, Y - C - A)                              # Yₜ = Cₜ + Aₜ
#     equation!(model, A; lagged = ρ * A, shock = :EPS_A => σ) # Aₜ = ρAₜ₋₁ + σεₜ
#     expectation!(model, EC, C)                               # EC is EₜCₜ₊₁
#     solution = solve(model)
#
# Each name stands for a vector that picks its variable, so `Y - C - A` is a row of Γ₀. What
# stands under `lagged` is the row of Γ₁: the variables of the period before.

using DSGE: gensys
using CSV, DataFrames, LinearAlgebra

struct GensysModel
    names::Vector{Symbol}                       # the variables, expectations included
    shocks::Vector{Symbol}
    Γ0::Vector{Vector{Float64}}                 # one row per equation
    Γ1::Vector{Vector{Float64}}
    Ψ::Vector{Vector{Float64}}
    forecast_rows::Vector{Int}                  # the equations that have an expectational error
end

GensysModel(names; shocks = Symbol[]) =
    GensysModel(collect(names), collect(shocks), [], [], [], Int[])

"One vector per variable, by name: the vector has a 1 at the place of the variable."
function variables(model::GensysModel)
    n = length(model.names)
    return NamedTuple(name => [Float64(i == j) for j in 1:n] for (i, name) in enumerate(model.names))
end

"""
    equation!(model, current; lagged, shock)

Add the equation `current`·xₜ = `lagged`·xₜ₋₁ + the shocks. `shock` is a pair such as
`:EPS_A => 0.3` (the shock and its coefficient) or a vector of pairs.
"""
function equation!(model::GensysModel, current; lagged = zero(current), shock = Pair{Symbol,Float64}[])
    push!(model.Γ0, current)
    push!(model.Γ1, lagged)
    row = zeros(length(model.shocks))
    for (name, coefficient) in (shock isa Pair ? [shock] : shock)
        place = findfirst(==(name), model.shocks)
        place === nothing && error("There is no shock $name in this model.")
        row[place] += coefficient
    end
    push!(model.Ψ, row)
    return model
end

"""
    expectation!(model, expectation, variable)

Say that `expectation` is the expectation of next period's `variable`:
`variable`ₜ = `expectation`ₜ₋₁ + ηₜ.
"""
function expectation!(model::GensysModel, expectation, variable)
    equation!(model, variable; lagged = expectation)
    push!(model.forecast_rows, length(model.Γ0))
    return model
end

"The solution xₜ = G xₜ₋₁ + H εₜ, with the names of the variables and the shocks."
struct Solution
    names::Vector{Symbol}
    shocks::Vector{Symbol}
    G::Matrix{Float64}
    H::Matrix{Float64}
end

"""
    existence_uniqueness(model) -> (exists, unique)

Whether the model has a stable solution, and whether it has only one.
"""
existence_uniqueness(model::GensysModel) = Tuple(last(run_gensys(model)) .== 1)

"""
    solve(model) -> Solution

Solve the model with gensys. Stops with an error unless there is exactly one stable solution.
"""
function solve(model::GensysModel)
    G, H, eu = run_gensys(model)
    eu == [1, 1] || error("The model has " * (eu[1] == 1 ? "more than one stable solution" :
                          "no stable solution") * ": gensys returned eu = $eu.")
    return Solution(model.names, model.shocks, G, H)
end

function run_gensys(model::GensysModel)
    n, equations = length(model.names), length(model.Γ0)
    equations == n || error("The model has $n variables and $equations equations.")
    rows(list) = Matrix(reduce(hcat, list)')
    Π = zeros(n, length(model.forecast_rows))
    for (column, row) in enumerate(model.forecast_rows)
        Π[row, column] = 1
    end
    Ψ = isempty(model.shocks) ? zeros(n, 0) : rows(model.Ψ)
    G, _, H, eu = gensys(rows(model.Γ0), rows(model.Γ1), zeros(n), Ψ, Π; verbose = :none)
    return G, H, eu
end

"""
    simulate(solution, ε; initial) -> DataFrame

The path of xₜ = G xₜ₋₁ + H εₜ. `ε` has one row per period and one column per shock.
`initial` gives the deviations of the period before the first as pairs (`:K => -0.75`); the
variables that are not named start at zero. The first column counts the periods from 1.
"""
function simulate(solution::Solution, ε::AbstractVecOrMat; initial = Pair{Symbol,Float64}[])
    periods = size(ε, 1)
    x = zeros(length(solution.names))
    for (name, value) in initial
        x[place(solution.names, name)] = value
    end
    paths = zeros(periods, length(x))
    for t in 1:periods
        x = solution.G * x + solution.H * ε[t, :]
        paths[t, :] = x
    end
    return insertcols!(DataFrame(paths, solution.names), 1, :period => 1:periods)
end

"""
    impulse_responses(solution, shock; periods = 40, size = 1) -> DataFrame

The responses to `shock` of size `size` in period 0, for `periods` periods. The first column
counts the periods from 0.
"""
function impulse_responses(solution::Solution, shock::Symbol; periods = 40, size = 1)
    ε = zeros(periods, length(solution.shocks))
    ε[1, place(solution.shocks, shock)] = size
    responses = simulate(solution, ε)
    responses.period .-= 1
    return responses
end

"""
    covariance(solution; variances) -> Matrix

The unconditional covariance matrix Σ of x when the shocks are uncorrelated and have the given
variances (1 each if not given). Σ solves Σ = GΣG' + HVH'; the model must have no unit root.
"""
function covariance(solution::Solution; variances = ones(length(solution.shocks)))
    (; G, H) = solution
    n = size(G, 1)
    Q = H * Diagonal(variances) * H'
    return reshape((LinearAlgebra.I - kron(G, G)) \ vec(Q), n, n)
end

function place(names, name)
    index = findfirst(==(name), names)
    index === nothing && error("There is no $name in $(names).")
    return index
end
