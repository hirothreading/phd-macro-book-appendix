# Optimal monetary policy when the interest rate cannot fall below zero and the efficient real rate
# follows a Markov chain with two states. This file has the model and optimal policy under
# discretion.
#
#     xₜ = (1-α₁) Eₜxₜ₊₁ - (iₜ - Eₜπₜ₊₁ - rₜ)/σ,   πₜ = β(1-α₂) Eₜπₜ₊₁ + κxₜ,   iₜ ≥ 0,
#
# with rₜ = r_L in the low state and rₜ = ρ = -ln β in the normal state. The central bank minimises
# E Σ βˢ (π² + ϑx²)/2. Vectors with one element per state have the order (low, normal), interest
# and inflation rates are per quarter, and losses are in the units of the squared rates.

using LinearAlgebra

include("../elb_coherency/model.jl")   # the chain, the regimes and the model with a rule

"""
Parameters. The defaults are the flatter calibration of the chapter, which follows Eggertsson and
Woodford (2003, footnote 36). They write σ for our 1/σ. ϑ is κ/9, the slope over the elasticity of
substitution.
"""
@kwdef struct TwoStateModel
    β::Float64 = 0.99      # discount factor
    σ::Float64 = 2.0       # coefficient of relative risk aversion
    κ::Float64 = 0.02      # slope of the Phillips curve
    ϑ::Float64 = κ / 9     # weight of the output gap in the loss
    α₁::Float64 = 0.0      # discounting in the dynamic IS equation
    α₂::Float64 = 0.0      # discounting in the Phillips curve
    p::Float64 = 0.9       # Pr(low | low)
    q::Float64 = 1.0       # Pr(normal | normal)
    r_L::Float64 = -0.005  # efficient real rate in the low state
end

transition_matrix(m::TwoStateModel) = transition_matrix(m.p, m.q)

"The efficient real rate in each state."
real_rates(m::TwoStateModel) = [m.r_L, steady_state_rate(m)]

"The expected number of periods in the low state, counted from its first period."
expected_duration(m::TwoStateModel) = 1 / (1 - m.p)

# 1. Discretion
#
# The central bank takes expectations as given. With ζ the multiplier on the bound, its conditions
# in each state are
#     ζ = -(ϑx + κπ) ≥ 0,  i ≥ 0,  ζi = 0.
# With the vector π of inflation in the two states, the private sector's equations give i = r - Sπ,
# and the definition of ζ gives ζ = -Hπ.

"The matrix S of Sπ + i = r."
function private_sector_matrix(m::TwoStateModel, P)
    return m.σ / m.κ * (I - (1 - m.α₁) * P) * (I - m.β * (1 - m.α₂) * P) - P
end

output_gap(m::TwoStateModel, P, π) = (I - m.β * (1 - m.α₂) * P) * π / m.κ

"The matrix H of ϑx + κπ = Hπ. In a state in which the bound is slack, its row of Hπ is zero."
targeting_matrix(m::TwoStateModel, P) = m.ϑ / m.κ * (I - m.β * (1 - m.α₂) * P) + m.κ * I

"""
    discretion_candidate(m, pir) -> (; regimes, x, π, i, ζ, loss)

The solution of the linear system in which policy is at its unconstrained optimum in the states in
which `pir` is true and the interest rate is zero in the others. Whether i ≥ 0 and ζ ≥ 0 hold is a
separate question: see `is_optimal`. `loss` is the expected discounted loss from each state on.
"""
function discretion_candidate(m::TwoStateModel, pir)
    P, r = transition_matrix(m), real_rates(m)
    S, H = private_sector_matrix(m, P), targeting_matrix(m, P)
    A, b = ifelse.(pir, H, S), ifelse.(pir, 0.0, r)
    is_singular(A) && return nothing
    π = A \ b
    x = output_gap(m, P, π)
    i = ifelse.(pir, r - S * π, 0.0)
    ζ = ifelse.(pir, 0.0, -H * π)
    return (; regimes = regime_name(pir), x, π, i, ζ, loss = discounted_loss(m, P, x, π))
end

"The expected discounted loss from each state on: L = ℓ + βPL with ℓ = (π² + ϑx²)/2."
discounted_loss(m::TwoStateModel, P, x, π) = (I - m.β * P) \ (@. (π^2 + m.ϑ * x^2) / 2)

"Whether a candidate satisfies the bound and has a multiplier that is not negative."
is_optimal(s) = all(>=(-1e-14), s.i) && all(>=(-1e-14), s.ζ)

"""
    discretion_solutions(m) -> vector of (; regimes, x, π, i, ζ, loss)

Every MSV solution under discretion, found by trying the four combinations of regimes. In
"(ZIR, PIR)" the interest rate is zero in the low state and the bound is slack in the normal state.
"""
function discretion_solutions(m::TwoStateModel)
    candidates = [discretion_candidate(m, pir) for pir in regime_combinations(2)]
    return [s for s in candidates if !isnothing(s) && is_optimal(s)]
end

"The solution under discretion with the given regimes, by default the one that returns to the target."
function discretion(m::TwoStateModel; regimes = "(ZIR, PIR)")
    solutions = filter(s -> s.regimes == regimes, discretion_solutions(m))
    isempty(solutions) && error("There is no solution $regimes under discretion for $m.")
    return only(solutions)
end

"""
    realised_path(m, s, crisis; periods) -> (; r, x, π, i)

One realisation of a solution `s` in which the low state lasts for the first `crisis` periods and
the normal state for the rest of the `periods`. The first element is the period of the shock, t = 0.
"""
function realised_path(m::TwoStateModel, s, crisis; periods = crisis + 10)
    state = [t <= crisis ? 1 : 2 for t in 1:periods]
    return (; r = real_rates(m)[state], x = s.x[state], π = s.π[state], i = s.i[state])
end

# 2. Closed forms under discretion

"""
The ratio θ of the slopes of demand and supply at the bound. With an absorbing normal state and a
negative r_L, the solution that returns to the target exists if and only if θ > 1. Discounting in
either equation raises θ.
"""
slope_ratio(m::TwoStateModel) =
    m.σ * (1 - (1 - m.α₁) * m.p) * (1 - m.β * (1 - m.α₂) * m.p) / (m.p * m.κ)

# The other closed forms are for the model without discounting (α₁ = α₂ = 0).

"""
The number Ψ that decides which solutions exist. It is the ratio, with the sign changed, of the
eigenvalues of SH⁻¹ that belong to the eigenvalues p+q-1 and 1 of the transition matrix. It is
above -1, and with an absorbing normal state it is positive if and only if θ > 1.
"""
function existence_ratio(m::TwoStateModel)
    requires_no_discounting(m)
    (; β, σ, κ, ϑ, p, q) = m
    λ = p + q - 1
    return (σ / κ * (1 - λ) * (1 - β * λ) - λ) * (κ^2 + ϑ * (1 - β)) / (κ^2 + ϑ * (1 - β * λ))
end

"""
The lowest real rate r_L for which a solution exists under discretion. Below zero the solutions are
(ZIR, PIR) and (ZIR, ZIR), and they exist for the same values. The result is 0 if there is none for
a negative rate, and -Inf if there is one for every negative rate.
"""
function lowest_real_rate(m::TwoStateModel)
    Ψ = existence_ratio(m)
    Ψ > 0 || return 0.0
    m.q == 1 && return -Inf
    return min(0.0, steady_state_rate(m) * (1 - m.q - Ψ * (1 - m.p)) / ((1 - m.q) * (1 + Ψ)))
end

requires_no_discounting(m::TwoStateModel) =
    m.α₁ == m.α₂ == 0 || error("The closed forms are for α₁ = α₂ = 0. Use discretion_solutions.")
