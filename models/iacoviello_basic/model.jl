# The basic model of Iacoviello (2005) as the book sets it out: the steady-state ratios, the
# reduced log-linear system and the responses to a monetary policy shock. Variables of the patient
# households have a prime, and those of the entrepreneurs have none.

using BookCode

"The calibration of the chapter. A period is a quarter."
Base.@kwdef struct IacovielloParameters
    β::Float64 = 0.99       # discount factor of patient households
    γ::Float64 = 0.98       # discount factor of entrepreneurs
    υ::Float64 = 0.03       # elasticity of output with respect to housing
    j::Float64 = 0.1        # weight of housing in utility
    m::Float64 = 0.89       # loan-to-value ratio
    η::Float64 = 1.01       # labour supply: the elasticity is 1/(η - 1)
    θ::Float64 = 0.75       # Calvo parameter
    X::Float64 = 1.05       # steady-state markup
    r_R::Float64 = 0.73     # interest rate smoothing
    r_π::Float64 = 0.27     # response to lagged inflation, in addition to one
    r_Y::Float64 = 0        # response to lagged output
end

"The monetary policy shock in percent: 0.29 percentage points at a quarterly rate."
const POLICY_SHOCK = 0.29

"The weight γₑ = mβ + (1-m)γ on the future house price in the entrepreneurs' demand for housing."
future_price_weight(p::IacovielloParameters) = p.m * p.β + (1 - p.m) * p.γ

"The steady state relative to output (`qh_Y` is q̄h̄/Ȳ, and so on) and the housing share h̄/H."
function steady_state(p::IacovielloParameters)
    (; β, γ, υ, j, m, X) = p
    γₑ = future_price_weight(p)
    qh_Y = γ * υ / (1 - γₑ) / X
    b_Y = β * m * qh_Y
    c_Y = υ / X * (1 - m * β) * (1 - γ) / (1 - γₑ)
    c′_Y = 1 - c_Y
    h_H = 1 / (1 + j / (1 - β) * c′_Y / qh_Y)
    return (; qh_Y, b_Y, c_Y, c′_Y, h_H)
end

"""
The reduced log-linear system of the chapter. Each equation is `future => current` and means
Eₜ[future] = current. Both sides list the variables with their coefficients. An equation
without a future side holds within the period.

The static variables `Eπ`, `Ec′` and `Eq` are the expected values of π, c′ and q in the next
period. The state `d` is the repayment that is due, dₜ = Rₜ₋₁ + bₜ₋₁, and `h_lag` is hₜ₋₁.
"""
function equations(p::IacovielloParameters)
    (; β, γ, υ, m, η, θ, X, r_R, r_π, r_Y) = p
    (; qh_Y, b_Y, c_Y, c′_Y, h_H) = steady_state(p)
    γₑ = future_price_weight(p)
    κ = (1 - θ) * (1 - θ * β) / θ
    ι = (1 - β) * h_H / (1 - h_H)
    labour = η - (1 - υ)
    return [
        # The expectations
        [:π => 1] => [:Eπ => 1],
        [:c′ => 1] => [:Ec′ => 1],
        [:q => 1] => [:Eq => 1],
        # Entrepreneurs' demand for housing
        [:c => -(1 - m * β), :Y => 1 - γₑ, :X => -(1 - γₑ), :q => γₑ] =>
            [:q => 1, :c => -(1 - m * β), :h => 1 - γₑ, :rr => m * β],
        # Interest rate rule; the shock is added to R
        [:R => 1] => [:R => r_R, :π => (1 - r_R) * (1 + r_π), :Y => (1 - r_R) * r_Y],
        # Next period's inherited housing and repayment
        [:h_lag => 1] => [:h => 1],
        [:d => 1] => [:R => 1, :b => 1],
        # Real interest rate
        [] => [:rr => -1, :R => 1, :Eπ => -1],
        # Euler equation of patient households
        [] => [:c′ => -1, :Ec′ => 1, :rr => -1],
        # Patient households' demand for housing
        [] => [:q => -1, :c′ => 1, :h => ι, :Ec′ => -β, :Eq => β],
        # Borrowing constraint
        [] => [:b => -1, :Eq => 1, :h => 1, :rr => -1],
        # Phillips curve
        [] => [:π => -1, :X => -κ, :Eπ => β],
        # Resource constraint
        [] => [:Y => -1, :c => c_Y, :c′ => c′_Y],
        # Production, with labour substituted out
        [] => [:Y => -1, :h_lag => η * υ / labour, :X => -(1 - υ) / labour,
               :c′ => -(1 - υ) / labour],
        # Entrepreneurs' budget constraint
        [] => [:c => -c_Y, :b => b_Y, :h => -qh_Y, :h_lag => qh_Y, :d => -b_Y / β,
               :π => b_Y / β, :Y => υ / X, :X => -υ / X],
    ]
end

const JUMPS = [:c′, :c, :q, :π]
const STATES = [:R, :h_lag, :d]
const STATICS = [:Y, :X, :h, :b, :rr, :Eπ, :Ec′, :Eq]
const VARIABLES = [JUMPS; STATES; STATICS]

"Write the equations as A₀EₜWₜ₊₁ = D₀Wₜ, with W in the order of `VARIABLES`, and solve them."
function solve_iacoviello(p::IacovielloParameters)
    row(side) = [sum(Float64[c for (name, c) in side if name == v]) for v in VARIABLES]
    A0 = reduce(vcat, row(future)' for (future, _) in equations(p))
    D0 = reduce(vcat, row(current)' for (_, current) in equations(p))
    return solve_linear_re(A0, D0; n_jump = length(JUMPS), n_state = length(STATES))
end

"""
    responses(p, shock; periods = 40) -> NamedTuple

Log-linear responses of all variables, and of the multiplier `λ` on the borrowing constraint,
to a monetary policy shock in quarter 0. The responses have the unit of `shock`.
"""
function responses(p::IacovielloParameters, shock::Real; periods::Integer = 40)
    impulse = [state == :R ? float(shock) : 0.0 for state in STATES]
    # One more quarter, because λ depends on the entrepreneurs' consumption in the next one.
    paths = impulse_responses(solve_iacoviello(p), impulse; periods = periods + 1)
    path(name) = paths[1:end-1, findfirst(==(name), VARIABLES)]
    c_next = paths[2:end, findfirst(==(:c), VARIABLES)]

    # Euler equation of the entrepreneurs, in which λ̄c̄ = β - γ.
    (; β, γ) = p
    λ = (-β * path(:c) + γ * c_next - γ * path(:rr)) / (β - γ) - path(:R)
    return (; (name => path(name) for name in VARIABLES)..., λ)
end
