# The financial accelerator model of Bernanke, Gertler and Gilchrist (1999) as the book sets it
# out: the 15 log-linear equations, their solution, and impulse responses with and without the
# financial accelerator.

using BookCode

"The table \"Calibration of BGG Model\" of the chapter. A period is a quarter."
Base.@kwdef struct AcceleratorParameters
    β::Float64 = 0.99           # discount factor
    η::Float64 = 3              # Frisch elasticity of labour supply
    α::Float64 = 0.35           # capital share of output
    labour_share::Float64 = 0.64    # (1-α)Ω, the share of household labour
    δ::Float64 = 0.025          # depreciation
    C_Y::Float64 = 0.51         # steady-state shares of output: consumption of households,
    I_Y::Float64 = 0.18         #   investment,
    G_Y::Float64 = 0.20         #   government spending,
    Ce_Y::Float64 = 0.11        #   and consumption of entrepreneurs
    K_N::Float64 = 2            # steady-state ratio of capital to net worth
    φ::Float64 = 0.25           # elasticity of the price of capital to I/K
    γ::Float64 = 1 - 0.0272     # survival probability of entrepreneurs
    θ::Float64 = 0.75           # Calvo parameter
    ρ::Float64 = 0.9            # interest rate smoothing
    ζ::Float64 = 0.11           # response of the interest rate to lagged inflation
    ϵ::Float64 = 0.96           # weight of the price of capital in the return on capital
    υ::Float64 = 0.2            # elasticity of the external finance premium to leverage
    ρa::Float64 = 1             # persistence of productivity
    ρg::Float64 = 0.95          # persistence of government spending
end

"Slope of the New Keynesian Phillips curve."
phillips_slope(p::AcceleratorParameters) = (1 - p.θ) * (1 - p.θ * p.β) / p.θ

"The two cases that the chapter compares. With υ = 0 there is no financial accelerator."
const ACCELERATOR_CASES = [
    "With the financial accelerator (υ = 0.2)" => 0.2,
    "Without (υ = 0)" => 0.0,
]

const JUMPS = [:C, :π, :Q]
const STATES = [:K, :N_lag, :Q_lag, :r_lag, :rn, :A, :G]

"""
The state that each shock moves, and the size of the shock in percent. The policy shock lowers
the annual interest rate by 25 basis points, and the interest rate of the model is quarterly.
The net worth shock ϵₙ enters the law of motion of net worth exactly as lagged net worth does,
so it is an impulse to `N_lag`.
"""
const SHOCKS = (
    monetary_policy = (state = :rn, size = -0.25 / 4),
    productivity = (state = :A, size = 1.0),
    government_spending = (state = :G, size = 1.0),
    net_worth = (state = :N_lag, size = 1.0),
)

"""
The equations of the chapter in log deviations from the steady state. Each one is
`future => current` and means Eₜ[future] = current. Both sides list the variables with their
coefficients. An equation without a future side holds within the period.

`K` is the capital stock that produces in t, chosen in t-1. The nominal interest rate `rn` is a
state, because the rule responds to lagged inflation only.
"""
function equations(p::AcceleratorParameters)
    (; β, η, α, labour_share, δ, C_Y, I_Y, G_Y, Ce_Y, K_N, φ, γ, ρ, ζ, ϵ, υ, ρa, ρg) = p
    κ = phillips_slope(p)
    R = 1 / β
    return [
        # Consumption Euler equation
        [:C => 1] => [:C => 1, :r => 1],
        # External finance premium
        [:rk => 1, :K => -υ] => [:r => 1, :N => -υ, :Q => υ],
        # New Keynesian Phillips curve
        [:π => β] => [:π => 1, :X => κ],
        # Law of motion of capital
        [:K => 1] => [:I => δ, :K => 1 - δ],
        # The lagged variables of the next period are those of today
        [:N_lag => 1] => [:N => 1],
        [:Q_lag => 1] => [:Q => 1],
        [:r_lag => 1] => [:r => 1],
        # Interest rate rule
        [:rn => 1] => [:rn => ρ, :π => ζ],
        # Productivity and government spending
        [:A => 1] => [:A => ρa],
        [:G => 1] => [:G => ρg],
        # Resource constraint
        [] => [:Y => -1, :C => C_Y, :I => I_Y, :G => G_Y, :Ce => Ce_Y],
        # Consumption of entrepreneurs
        [] => [:Ce => -1, :N => 1],
        # Return on capital
        [] => [:rk => -1, :Y => 1 - ϵ, :K => -(1 - ϵ), :X => -(1 - ϵ), :Q => ϵ, :Q_lag => -1],
        # Price of capital
        [] => [:Q => -1, :I => φ, :K => -φ],
        # Production function
        [] => [:Y => -1, :A => 1, :K => α, :H => labour_share],
        # Labour market
        [] => [:Y => 1, :H => -(1 + 1 / η), :X => -1, :C => -1],
        # Law of motion of net worth
        [] => [:N => -1, :rk => γ * R * K_N, :r_lag => 1 - γ * R * K_N, :N_lag => 1],
        # Fisher equation, rn = r + Eπ′, with expected inflation from the Phillips curve
        [] => [:rn => -1, :r => 1, :π => 1 / β, :X => κ / β],
    ]
end

"""
    solve_accelerator(p) -> (; names, solution)

Write the equations as A₀EₜWₜ₊₁ = D₀Wₜ and solve them. `names` lists the variables in the order
of the solution: jumps, states, static variables.
"""
function solve_accelerator(p::AcceleratorParameters)
    system = equations(p)
    used = unique(first(term) for (future, current) in system for term in [future; current])
    names = [JUMPS; STATES; setdiff(used, JUMPS, STATES)]

    coefficients(side) = [sum(Float64[c for (name, c) in side if name == n]) for n in names]
    A0 = reduce(vcat, coefficients(future)' for (future, _) in system)
    D0 = reduce(vcat, coefficients(current)' for (_, current) in system)
    solution = solve_linear_re(A0, D0; n_jump = length(JUMPS), n_state = length(STATES))
    return (; names, solution)
end

"""
    responses(p, shock; periods = 12) -> NamedTuple

Impulse responses of all variables to one of the `SHOCKS` in period 0, in percent, and of the
external finance premium, `premium`. Interest rates and the premium are quarterly.
"""
function responses(p::AcceleratorParameters, shock::Symbol; periods::Integer = 12)
    (; names, solution) = solve_accelerator(p)
    (; state, size) = SHOCKS[shock]
    impulse = [name == state ? size : 0.0 for name in STATES]
    # One more period, because the premium depends on the capital stock of the next period.
    paths = impulse_responses(solution, impulse; periods = periods + 1)
    path(name) = paths[:, findfirst(==(name), names)]

    leverage = path(:Q)[1:end-1] + path(:K)[2:end] - path(:N)[1:end-1]
    return (; (name => path(name)[1:end-1] for name in names)..., premium = p.υ * leverage)
end
