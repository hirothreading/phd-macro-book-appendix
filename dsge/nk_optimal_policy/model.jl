# Optimal monetary policy after a cost-push shock when the steady state is efficient, solved with
# gensys. The central bank minimises the discounted sum of (π² + ϑx²)/2 subject to the Phillips
# curve. gensys does not derive optimality conditions, so the model has the first-order
# conditions of the chapter on optimal monetary policy in the New Keynesian model:
#
#     discretion    the targeting rule xₜ = -(κ/ϑ)πₜ
#     commitment    πₜ = ξₜ - ξₜ₋₁ and ϑxₜ = -κξₜ
#
# ξ is the multiplier of the Phillips curve. Under commitment it is a state variable, which starts
# at zero: the Phillips curve of the period before the plan does not bind the central bank.
# x is the gap between output and its efficient level. All variables are in percent, and
# inflation is quarterly.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

"The model of optimal policy, under commitment or under discretion."
function optimal_policy_model(; commitment, ρ_u,
                              β = 0.99,     # discount factor
                              σ = 1,        # relative risk aversion
                              φ = 5,        # inverse Frisch elasticity
                              α = 0.25,     # one minus the elasticity of output to labour
                              ϵ = 9,        # elasticity of substitution between goods
                              ϕ = 0.75)     # probability that a price cannot change
    Θ = (1 - α) / (1 - α + α * ϵ)
    κ = (1 - ϕ) * (1 - β * ϕ) / ϕ * Θ * (σ + (φ + α) / (1 - α))      # slope of the Phillips curve
    ϑ = κ / ϵ                                                        # weight of the output gap
    names = commitment ? [:x, :pi, :u, :p, :Epi, :ξ] : [:x, :pi, :u, :p, :Epi]
    model = GensysModel(names; shocks = [:eps_u])
    v = variables(model)
    (; x, pi, u, p, Epi) = v

    equation!(model, pi - β * Epi - κ * x - u)                       # Phillips curve
    if commitment
        equation!(model, pi - v.ξ; lagged = -v.ξ)                    # first-order condition for π
        equation!(model, ϑ * x + κ * v.ξ)                            # first-order condition for x
    else
        equation!(model, x + κ / ϑ * pi)                             # targeting rule
    end
    equation!(model, u; lagged = ρ_u * u, shock = :eps_u => 1)       # cost-push shock
    equation!(model, p - pi; lagged = p)                             # price level
    expectation!(model, Epi, pi)                                     # Epi is Eₜpiₜ₊₁
    return model
end

"""
The files of `results/`: the responses to a cost-push shock of one percent in quarters 0 to 12.
The price level p is relative to the quarter before the shock. It has a unit root, which gensys
counts as stable.
"""
function results()
    files = Pair{String,DataFrame}[]
    for (policy, commitment) in ["discretion" => false, "commitment" => true],
        (persistence, ρ_u) in ["transitory" => 0, "persistent" => 0.8]
        solution = solve(optimal_policy_model(; commitment, ρ_u))
        irfs = impulse_responses(solution, :eps_u; periods = 13)
        push!(files, "$(policy)_$(persistence)_irfs.csv" => irfs[:, [:period, :x, :pi, :u, :p]])
    end
    return files
end
