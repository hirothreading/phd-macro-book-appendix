# The three-equation New Keynesian model with a Taylor-type rule that responds to current inflation
# and the current output gap.

"Parameters, as in the Calvo model. κ is the slope of the New Keynesian Phillips curve."
@kwdef struct DeterminacyParameters
    β::Float64 = 0.99    # discount factor
    σ::Float64 = 1.0     # coefficient of relative risk aversion
    φ::Float64 = 1.0     # inverse Frisch elasticity
    ϕ::Float64 = 0.75    # probability that a firm cannot change its price
    κ::Float64 = (1 - ϕ) * (1 - ϕ * β) / ϕ * (σ + φ)
end

"The matrix A of Xₜ = A EₜXₜ₊₁ + B Vₜ, with Xₜ = (ỹₜ, πₜ)."
function system_matrix(ϕ_π, ϕ_y, p::DeterminacyParameters)
    (; β, σ, κ) = p
    return [σ    1-β*ϕ_π
            κ*σ  κ+β*(σ+ϕ_y)] / (σ + ϕ_y + κ * ϕ_π)
end

"""
The response to inflation above which the equilibrium is unique, given a response ϕ_y ≥ 0 to
the output gap: ϕ_π + (1-β)ϕ_y/κ = 1.
"""
smallest_inflation_response(ϕ_y, p::DeterminacyParameters) = 1 - (1 - p.β) * ϕ_y / p.κ
