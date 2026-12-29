# The financial accelerator model of Bernanke, Gertler and Gilchrist (1999), solved with gensys.
# The equations are the linearised model of the chapter on financial frictions, with its
# calibration and the shock to net worth of its numerical results. Every variable is a percentage
# deviation from the steady state, and rates are quarterly, in percentage points. K is capital at
# the end of the period, so the chapter's Kₜ is the lagged K. A period is a quarter.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:Y, :C, :I, :G, :C_e, :r, :N, :r_k, :Q, :X, :K, :H, :pi, :r_n, :A, :premium]
const RATES = [:r, :r_k, :pi, :r_n, :premium]

"The model. Without the financial accelerator υ is zero: the premium does not depend on leverage."
function accelerator_model(; υ = 0.2, ρ_a = 1, ρ_g = 0.95,
                           β = 0.99,                # discount factor
                           η = 3,                   # Frisch elasticity of labour supply
                           α = 0.35,                # capital share of output
                           labour_share = 0.64,     # (1-α)Ω, the share of household labour
                           δ = 0.025,               # depreciation
                           C_Y = 0.51, I_Y = 0.18, G_Y = 0.2, Ce_Y = 0.11,   # shares of output
                           K_N = 2,                 # capital relative to net worth
                           φ = 0.25,                # elasticity of the price of capital to I/K
                           γ = 1 - 0.0272,          # survival probability of entrepreneurs
                           θ = 0.75,                # Calvo parameter
                           ρ = 0.9, ζ = 0.11,       # interest rate rule
                           ϵ = 0.96,                # weight of the price of capital in its return
                           s_r = -0.25 / 4,         # a cut of 25 basis points at an annual rate
                           s_a = 1, s_g = 1)
    κ = (1 - θ) * (1 - θ * β) / θ                   # slope of the Phillips curve
    leverage = γ * K_N / β                          # γRK/N in the steady state, with R = 1/β
    model = GensysModel([VARIABLES; :EC; :Er_k; :Epi]; shocks = [:eps_r, :eps_a, :eps_g, :eps_n])
    (; Y, C, I, G, C_e, r, N, r_k, Q, X, K, H, pi, r_n, A, premium, EC, Er_k, Epi) = variables(model)

    # Aggregate demand
    equation!(model, Y - C_Y * C - I_Y * I - G_Y * G - Ce_Y * C_e)   # resource constraint
    equation!(model, C - EC + r)                                     # consumption Euler equation
    equation!(model, C_e - N)                                        # consumption of entrepreneurs
    equation!(model, Er_k - r + υ * (N - Q - K))                     # external finance premium
    equation!(model, r_k - (1 - ϵ) * (Y - X) - ϵ * Q; lagged = -(1 - ϵ) * K - Q)   # return on capital
    equation!(model, Q - φ * I; lagged = -φ * K)                     # price of capital

    # Aggregate supply
    equation!(model, Y - A - labour_share * H; lagged = α * K)       # production
    equation!(model, Y - H - X - C - H / η)                          # labour market
    equation!(model, pi + κ * X - β * Epi)                           # Phillips curve

    # State variables
    equation!(model, K - δ * I; lagged = (1 - δ) * K)                # capital
    equation!(model, N - leverage * r_k; lagged = (1 - leverage) * r + N, shock = :eps_n => 1)   # net worth

    # Monetary policy and exogenous processes
    equation!(model, r_n; lagged = ρ * r_n + ζ * pi, shock = :eps_r => s_r)   # interest rate rule
    equation!(model, r_n - r - Epi)                                  # Fisher equation
    equation!(model, A; lagged = ρ_a * A, shock = :eps_a => s_a)     # productivity
    equation!(model, G; lagged = ρ_g * G, shock = :eps_g => s_g)     # government spending

    equation!(model, premium - Er_k + r)                             # definition of the premium
    expectation!(model, EC, C)                                       # EC is EₜCₜ₊₁
    expectation!(model, Er_k, r_k)                                   # Er_k is Eₜr_kₜ₊₁
    expectation!(model, Epi, pi)                                     # Epi is Eₜpiₜ₊₁
    return model
end

"""
The responses to a shock in quarters 0 to 12. Rates are at an annual rate, and K is the stock
that produces in the quarter, which was chosen in the quarter before.
"""
function responses(solution, shock)
    irfs = impulse_responses(solution, shock; periods = 13)[:, [:period; VARIABLES]]
    irfs[:, RATES] .*= 4
    irfs.K = [0; irfs.K[1:end-1]]
    return irfs
end

"""
The files of `results/`: five shocks, with and without the accelerator. If ρ_a = 1, the case of
`permanent`, productivity has a unit root, which gensys counts as stable. The other three shocks
do not depend on ρ_a.
"""
function results()
    files = Pair{String,DataFrame}[]
    for (name, υ) in ["accelerator" => 0.2, "no_accelerator" => 0]
        permanent = solve(accelerator_model(; υ))
        persistent = solve(accelerator_model(; υ, ρ_a = 0.95))
        push!(files,
              "monetary_policy_$(name)_irfs.csv" => responses(permanent, :eps_r),
              "productivity_permanent_$(name)_irfs.csv" => responses(permanent, :eps_a),
              "productivity_persistent_$(name)_irfs.csv" => responses(persistent, :eps_a),
              "government_spending_$(name)_irfs.csv" => responses(permanent, :eps_g),
              "net_worth_$(name)_irfs.csv" => responses(permanent, :eps_n))
    end
    return files
end
