# The real business cycle model with external habits and investment adjustment costs, solved with
# gensys. The habits and the adjustment costs are those of the chapter on real dynamics in the
# RBC model. Every variable is a percentage deviation from the steady state. k is capital at
# the start of the period and k_next the capital chosen in the period, kₜ₊₁ in the book.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:c, :l, :y, :i, :k, :lambda, :q, :A]

"The model with habits of strength γ and adjustment costs κ. At zero each of the two is absent."
function habits_model(; γ, κ, β = 0.99, α = 0.36, δ = 0.025, σ = 4, φ = 1, ρ = 0.95)
    s = α * δ / (1 / β + δ - 1)                              # investment share of output
    r = 1 - β * (1 - δ)                                      # weight of the marginal product of capital
    expectations = κ > 0 ? [:Elambda, :Ey, :Eq, :Ei] : [:Elambda, :Ey, :Eq]
    model = GensysModel([VARIABLES; :k_next; expectations]; shocks = [:EPS_A])
    x = variables(model)
    (; c, l, y, i, k, lambda, q, A, k_next, Elambda, Ey, Eq) = x

    equation!(model, lambda + σ * c; lagged = γ * (σ - 1) * c)       # marginal utility
    equation!(model, (1 + φ) * l - lambda - y)                       # labour market
    equation!(model, lambda + q - Elambda - r * (Ey - k_next) - β * (1 - δ) * Eq)   # Euler equation
    equation!(model, y - A - α * k - (1 - α) * l)                    # production
    equation!(model, y - (1 - s) * c - s * i)                        # resource constraint
    equation!(model, k_next - (1 - δ) * k - δ * i)                   # capital
    equation!(model, k; lagged = k_next)                             # capital at the start of the period
    equation!(model, A; lagged = ρ * A, shock = :EPS_A => 1)         # technology
    expectation!(model, Elambda, lambda)                             # Elambda is Eₜλₜ₊₁
    expectation!(model, Ey, y)                                       # Ey is Eₜyₜ₊₁
    expectation!(model, Eq, q)                                       # Eq is Eₜqₜ₊₁

    if κ > 0                                                         # first-order condition for investment
        equation!(model, (1 + β) * i - β * x.Ei - q / κ; lagged = i)
        expectation!(model, x.Ei, i)                                 # Ei is Eₜiₜ₊₁
    else
        equation!(model, q)                                          # without the costs Tobin's q is constant
    end
    return model
end

"The files of `results/`: the responses to a one percent technology shock in three versions."
function results()
    irfs(; γ, κ) = impulse_responses(solve(habits_model(; γ, κ)), :EPS_A)[:, [:period; VARIABLES]]
    return ["irfs_no_habits.csv" => irfs(γ = 0, κ = 0),
            "irfs_habits.csv" => irfs(γ = 0.95, κ = 0),
            "irfs_habits_adjustment_costs.csv" => irfs(γ = 0.95, κ = 5.74)]
end
