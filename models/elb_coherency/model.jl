# Existence and number of minimum state variable (MSV) solutions when the interest rate cannot fall
# below zero: a flexible-price (Fisherian) model and the three-equation New Keynesian model.
#
# The natural real rate r follows a Markov chain. In an MSV solution inflation, the output gap and
# the interest rate depend only on the current state, so a solution is one number per state for
# each of them. A state is in one of two regimes:
#   PIR (positive interest rate): i = ρ + ϕ_π π + ϕ_y x,
#   ZIR (zero interest rate):     i = 0.

using LinearAlgebra

include("../nk_optimal_policy/model.jl")   # for the slope of the Phillips curve

"""
The flexible-price model:

    iₜ = rₜ + Eₜπₜ₊₁,  iₜ = max(0, ρ + ϕ_π πₜ).
"""
@kwdef struct FisherianModel
    β::Float64 = 0.99     # discount factor
    ϕ_π::Float64 = 1.5    # response of the interest rate to inflation
end

"""
The New Keynesian model:

    xₜ = Eₜxₜ₊₁ - (iₜ - Eₜπₜ₊₁ - rₜ)/σ,  πₜ = βEₜπₜ₊₁ + κxₜ,  iₜ = max(0, ρ + ϕ_π πₜ + ϕ_y xₜ).

The default κ is that of the chapter on optimal policy. It stays the same when σ is changed here.
"""
@kwdef struct NewKeynesianModel
    β::Float64 = 0.99     # discount factor
    σ::Float64 = 1.0      # coefficient of relative risk aversion
    κ::Float64 = slope_and_weight(OptimalPolicyParameters()).κ
    ϕ_π::Float64 = 1.5    # response of the interest rate to inflation
    ϕ_y::Float64 = 0.0    # response of the interest rate to the output gap
end

"The real interest rate in the steady state with zero inflation."
steady_state_rate(m) = -log(m.β)

"The transition matrix P of the states (low, normal), with p = Pr(low|low) and q = Pr(normal|normal)."
transition_matrix(p, q) = [p 1-p; 1-q q]

# 1. The linear system of each combination of regimes
#
# With π the vector of inflation in each state, expected inflation is Pπ. Substituting the output
# gap out of the New Keynesian model leaves one equation per state in both models:
#     Sπ + i = r,  with i = ρ + Tπ in PIR and i = 0 in ZIR.

"The matrix S of Sπ + i = r."
private_sector_matrix(m::FisherianModel, P) = -P
private_sector_matrix(m::NewKeynesianModel, P) = m.σ / m.κ * (I - P) * (I - m.β * P) - P

"The matrix T of the interest rate rule without the bound, i = ρ + Tπ."
rule_matrix(m::FisherianModel, P) = m.ϕ_π * Matrix(I, size(P))
rule_matrix(m::NewKeynesianModel, P) = m.ϕ_π * I + m.ϕ_y / m.κ * (I - m.β * P)

"The output gap in each state, from the Phillips curve. It is zero when prices are flexible."
output_gap(m::FisherianModel, P, π) = zero(π)
output_gap(m::NewKeynesianModel, P, π) = (I - m.β * P) * π / m.κ

"The matrix of a combination of regimes: S, plus the row of T in every state in which `pir` is true."
regime_matrix(m, P, pir) = private_sector_matrix(m, P) + Diagonal(pir) * rule_matrix(m, P)

"""
All combinations of regimes for `k` states, 2ᵏ of them. For the states (low, normal) the order is
(PIR, PIR), (ZIR, PIR), (PIR, ZIR), (ZIR, ZIR).
"""
regime_combinations(k) = vec([collect(pir) for pir in Iterators.product(fill((true, false), k)...)])

"Regimes in words, such as (ZIR, PIR)."
regime_name(pir) = "(" * join(ifelse.(pir, "PIR", "ZIR"), ", ") * ")"

# 2. All MSV solutions

"""
    msv_solutions(m, P, r) -> vector of (; regimes, π, x, i)

Every MSV solution for the transition matrix `P` and the real rate `r` in each state. Each
combination of regimes is a linear system. Its solution is an MSV solution of the model if the
rate that the rule asks for is non-negative in the states that are in PIR and negative in the
others. A combination whose determinant is zero is left out: it has no solution, or infinitely
many for a particular value of r.
"""
function msv_solutions(m, P, r)
    ρ = steady_state_rate(m)
    solutions = @NamedTuple{regimes::String, π::Vector{Float64}, x::Vector{Float64}, i::Vector{Float64}}[]
    for pir in regime_combinations(length(r))
        A = regime_matrix(m, P, pir)
        is_singular(A) && continue
        π = A \ (r - ρ * pir)
        rule_rate = ρ .+ rule_matrix(m, P) * π
        (rule_rate .>= 0) == pir || continue
        push!(solutions, (; regimes = regime_name(pir), π, x = output_gap(m, P, π), i = max.(0, rule_rate)))
    end
    return solutions
end

"Whether a determinant is zero up to rounding."
is_singular(A) = abs(det(A)) < 1e-12

# 3. The same-sign test
#
# Gourieroux, Laffont and Monfort (1980), as restated by Ascari and Mavroeidis (2022): there is
# exactly one MSV solution for every value of r if and only if the determinants of all combinations
# of regimes have the same sign.

"The determinants of all combinations of regimes, in the order of `regime_combinations`."
regime_determinants(m, P) = [det(regime_matrix(m, P, pir)) for pir in regime_combinations(size(P, 1))]

"Whether the determinants of all combinations of regimes are non-zero and have the same sign."
function same_sign(m, P)
    determinants = regime_determinants(m, P)
    return all(>(1e-12), determinants) || all(<(-1e-12), determinants)
end

"""
The upper bound on ϕ_π that settles the test for two states and a rule with ϕ_y = 0. The
determinants have the same sign if and only if ϕ_π < 1 and the bound is either negative or above
ϕ_π. It depends on p and q only through λ = p+q-1, the autocorrelation of r.
"""
passive_rule_bound(m::FisherianModel, λ) = λ
passive_rule_bound(m::NewKeynesianModel, λ) = λ - (1 - λ) * (1 - m.β * λ) * m.σ / m.κ

# 4. Closed forms when the normal state is absorbing (q = 1), r = ρ in it, and ϕ_y = 0

"""
The slope of demand at the bound relative to the slope of supply in the low state. Supply is
vertical when prices are flexible, so θ = 0.
"""
slope_ratio(m::FisherianModel, p) = 0.0
slope_ratio(m::NewKeynesianModel, p) = m.σ * (1 - p) * (1 - m.β * p) / (p * m.κ)

"Inflation in the absorbing normal state. The ZIR solution exists if ϕ_π > 1."
normal_state_inflation(m, regime) = regime == "PIR" ? 0.0 : -steady_state_rate(m)

"""
    low_state_inflation(m, p, r_L, low, normal)

Inflation in the low state when the regimes in the low and the normal state are `low` and
`normal`, each "PIR" or "ZIR". Whether that regime is consistent with the solution is a separate
question: see `lowest_real_rate`.
"""
function low_state_inflation(m, p, r_L, low, normal)
    requires_inflation_only_rule(m)
    θ, ρ = slope_ratio(m, p), steady_state_rate(m)
    expected_shift = (1 - p * (1 - θ)) * normal_state_inflation(m, normal)
    low == "PIR" && return (r_L - ρ + expected_shift) / (m.ϕ_π - p * (1 - θ))
    return -(r_L + expected_shift) / (p * (1 - θ))
end

"The output gap in the low state that goes with inflation π_L there."
function low_state_output_gap(m::NewKeynesianModel, p, π_L, normal)
    return (π_L - m.β * (p * π_L + (1 - p) * normal_state_inflation(m, normal))) / m.κ
end

"""
Demand in the low state: the output gap at which the dynamic IS equation and the rule hold for
inflation π_L, when inflation and the output gap are zero in the normal state. It has a kink at
π_L = -ρ/ϕ_π, where the interest rate reaches zero.
"""
function demand(m::NewKeynesianModel, p, r_L, π_L)
    requires_inflation_only_rule(m)
    i = max(0, steady_state_rate(m) + m.ϕ_π * π_L)
    return (r_L - i + p * π_L) / (m.σ * (1 - p))
end

"Supply in the low state: the output gap from the Phillips curve, under the same assumption."
supply(m::NewKeynesianModel, p, π_L) = low_state_output_gap(m, p, π_L, "PIR")

"""
    lowest_real_rate(m, p, normal)

The real rate r_L at which the rule asks for an interest rate of exactly zero in the low state,
given the regime in the normal state. With an active rule (ϕ_π > 1):

  * if θ < 1, there are two solutions for r_L above it (PIR and ZIR in the low state) and none below;
  * if θ > 1, there is one solution for every r_L: PIR above it and ZIR below.
"""
function lowest_real_rate(m, p, normal)
    requires_inflation_only_rule(m)
    θ, ρ = slope_ratio(m, p), steady_state_rate(m)
    normal == "PIR" && return ρ * p * (1 - θ) / m.ϕ_π
    return ρ * (1 - p * (1 - θ) * (1 - 1 / m.ϕ_π))
end

requires_inflation_only_rule(m::FisherianModel) = nothing
requires_inflation_only_rule(m::NewKeynesianModel) =
    m.ϕ_y == 0 || error("The closed forms are for a rule with ϕ_y = 0. Use msv_solutions.")

"""
The persistence p at which θ = 1: the smaller root of βp² - (1+β+κ/σ)p + 1 = 0. θ is above one for
a lower p and below one for a higher p.
"""
function persistence_threshold(m::NewKeynesianModel)
    (; β, σ, κ) = m
    b = 1 + β + κ / σ
    return (b - sqrt(b^2 - 4β)) / 2β
end
