# The steady state of the model as a function of the supply of government debt. The equations are
# those of the steady_state_model block of defk_liquidity.mod.

"The parameters on which the steady state of q and of the convenience yield depends."
const STEADY_STATE_PARAMETERS = (β = 0.9934, γ = 0.34, δ = 0.0242, θ = 0.792, ϕ = 0.309, ϰ = 0.00945)

"""
    steady_state_prices(debt_ratio; β, γ, δ, θ, ϕ, ϰ) -> (; q, r_k, R, convenience_yield)

The price of equity, the rental rate of capital, the gross real interest rate and the
convenience yield (in annual percent) when government debt is `debt_ratio` times annual output.

The financing constraint of investment gives rᵏ = a - bq. With it, the Euler equation for equity
is a quadratic in q. If its root is below 1, there is enough debt for the constraint not to bind:
then q = 1, the convenience yield is zero and rᵏ = 1/β - (1 - δ).

The convenience yield is the spread between a bond without convenience services, which pays 1/β,
and government debt, which pays R.
"""
function steady_state_prices(debt_ratio; β, γ, δ, θ, ϕ, ϰ)
    scale = ϰ * (1 + 4 * debt_ratio / γ)
    a, b = δ / scale, (δ * θ + ϰ * (1 - δ) * ϕ) / scale
    c = ϕ * (1 - δ) - b
    quadratic = (θ / β - θ * (1 - δ - b) + ϰ * c,
                 1 - δ - b - a * θ + ϰ * (a - c) - 1 / β,
                 a * (1 - ϰ))
    q = max(smaller_root(quadratic...), 1)
    r_k = q > 1 ? a - b * q : 1 / β - (1 - δ)
    Λ = ϰ * (q - 1) / (1 - θ * q)
    R = 1 / (β * (1 + Λ))
    return (; q, r_k, R, convenience_yield = 400 * (1 / β - R))
end

"The root of ax² + bx + c = 0 with the minus sign, which is the smaller one if a > 0."
smaller_root(a, b, c) = (-b - sqrt(b^2 - 4 * a * c)) / (2 * a)
