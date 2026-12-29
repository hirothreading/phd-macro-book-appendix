# Optimal monetary policy after a cost-push shock when the steady state is efficient: the policy
# functions under discretion and under commitment.

"Parameters, with the values the book takes from Galí (2015)."
@kwdef struct OptimalPolicyParameters
    β::Float64 = 0.99    # discount factor
    σ::Float64 = 1.0     # coefficient of relative risk aversion
    φ::Float64 = 5.0     # inverse Frisch elasticity
    α::Float64 = 0.25    # one minus the elasticity of output with respect to labour
    ϵ::Float64 = 9.0     # elasticity of substitution between varieties
    ϕ::Float64 = 0.75    # probability that a firm cannot change its price
end

"""
The slope κ of the New Keynesian Phillips curve, πₜ = βEₜπₜ₊₁ + κxₜ + uₜ, and the weight ϑ of
the output gap in the loss function, πₜ² + ϑxₜ².
"""
function slope_and_weight(p::OptimalPolicyParameters)
    (; β, σ, φ, α, ϵ, ϕ) = p
    Θ = (1 - α) / (1 - α + α * ϵ)
    λ = (1 - ϕ) * (1 - β * ϕ) / ϕ * Θ
    κ = λ * (σ + (φ + α) / (1 - α))
    return (; κ, ϑ = κ / ϵ)
end

"""
    discretion(u, p; ρ_u) -> (; x, π, p̌)

The output gap, inflation and the price level relative to the period before the shock, for a
path `u` of the cost-push shock whose persistence is `ρ_u`:

    πₜ = ϑ/D uₜ,  xₜ = -κ/D uₜ,  with D = κ² + ϑ(1-βρ_u).
"""
function discretion(u, p::OptimalPolicyParameters; ρ_u)
    (; κ, ϑ) = slope_and_weight(p)
    D = κ^2 + ϑ * (1 - p.β * ρ_u)
    inflation = ϑ / D * u
    return (; x = -κ / D * u, π = inflation, p̌ = cumsum(inflation))
end

"""
    commitment(u, p; ρ_u) -> (; x, π, p̌)

The same variables under commitment. With δ the stable root of the difference equation for the
price level,

    p̌ₜ = δp̌ₜ₋₁ + δ/(1-δβρ_u) uₜ,  xₜ = -(κ/ϑ)p̌ₜ,  πₜ = p̌ₜ - p̌ₜ₋₁.
"""
function commitment(u, p::OptimalPolicyParameters; ρ_u)
    (; κ, ϑ) = slope_and_weight(p)
    β = p.β
    γ = ϑ / (ϑ * (1 + β) + κ^2)
    δ = (1 - sqrt(1 - 4β * γ^2)) / (2γ * β)
    p̌ = zeros(length(u))
    previous = 0.0
    for t in eachindex(u)
        p̌[t] = previous = δ * previous + δ / (1 - δ * β * ρ_u) * u[t]
    end
    return (; x = -κ / ϑ * p̌, π = diff([0; p̌]), p̌)
end
