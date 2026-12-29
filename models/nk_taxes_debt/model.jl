# Optimal monetary and fiscal policy when the government can only raise distortionary taxes,
# following Ferrero (2012) and Benigno and Woodford (2003): the response to a one-off fiscal stress.

"Parameters, with the values of Ferrero (2012), which are those of Benigno and Woodford (2003)."
@kwdef struct TaxesDebtParameters
    β::Float64 = 0.99      # discount factor
    σ::Float64 = 0.157     # coefficient of relative risk aversion, divided by the consumption share
    ω::Float64 = 0.473     # elasticity of real marginal cost with respect to output, for given consumption
    κ::Float64 = 0.0236    # slope of the Phillips curve
    ϵ::Float64 = 10.0      # elasticity of substitution between varieties
    τ::Float64 = 0.2       # steady-state tax rate on sales
    debt::Float64 = 0.6    # steady-state government debt relative to annual output
end

"""
The coefficients of the policy problem: the weight ϑ of the output gap in the loss function
πₜ² + ϑxₜ², the effect ψ of the tax gap in the Phillips curve, and the effects b_y and b_τ of
output and taxes on the government's surplus.
"""
function coefficients(p::TaxesDebtParameters)
    (; β, σ, ω, κ, ϵ, τ, debt) = p
    surplus = (1 - β) * 4debt        # relative to quarterly output
    b_τ = τ / surplus
    return (; ϑ = κ / ϵ, ψ = τ / (1 - τ) / (ω + σ), b_y = b_τ - σ, b_τ)
end

"""
    fiscal_stress(p; periods, f = 1.0) -> (; x, π, tax, debt)

Optimal responses to an unexpected fiscal stress `f` in period 0 that is over after one period,
from the timeless perspective: the output gap, inflation, the tax gap and government debt, in
the unit of `f`.

The multiplier ζ on the government's budget constraint is a random walk. It jumps in period 0
and stays there, so all variables are constant from period 1 on.
"""
function fiscal_stress(p::TaxesDebtParameters; periods, f = 1.0)
    (; β, σ, κ) = p
    (; ϑ, ψ, b_y, b_τ) = coefficients(p)

    # Responses to a jump of ζ by one, from the first-order conditions
    π₀ = 1 + (1 - β) * b_τ / (κ * ψ)
    x₁ = (1 - β) * (b_y - b_τ / ψ) / ϑ
    x₀ = x₁ + σ / ϑ
    tax₀ = (π₀ / κ - x₀) / ψ         # Phillips curve, expected inflation is zero
    tax₁ = -x₁ / ψ

    # The government's budget constraint: S is the present value of its surpluses
    S₁ = b_y * x₁ + b_τ * tax₁
    S₀ = (1 - β) * (b_y * x₀ + b_τ * tax₀) + β * S₁
    ζ = f / (S₀ + π₀ + σ * x₀)

    path(first, later) = ζ * [first; fill(later, periods)]
    return (; x = path(x₀, x₁), π = path(π₀, 0.0), tax = path(tax₀, tax₁),
            debt = ζ * fill(S₁ + σ * x₁, periods + 1))
end
