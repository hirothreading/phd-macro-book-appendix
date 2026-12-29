# Unconventional monetary policy in reduced form, when the policy rate cannot fall below zero: the
# New Keynesian model in which demand depends on a weighted average of the policy rate and the
# notional rate, the rate that the rule would set without the bound.
#
#     xₜ = Eₜxₜ₊₁ - (iᵘₜ - Eₜπₜ₊₁ - rₜ)/σ,    πₜ = βEₜπₜ₊₁ + κxₜ,
#     iᵘₜ = (1-α_u)iₜ + α_u iⁿₜ,             iₜ = max(0, iⁿₜ),       iⁿₜ = ρ + ϕ_π πₜ + ϕ_y xₜ.
#
# With α_u = 0 this is the model of ../elb_coherency/. With α_u = 1 the bound does not matter. The
# model of ../elb_coherency/ supplies the parameters, the regimes PIR and ZIR, and the matrices.

include("../elb_coherency/model.jl")

@kwdef struct UnconventionalPolicyModel{M}
    conventional::M = NewKeynesianModel()    # the model without unconventional policy
    α_u::Float64 = 0.5                       # weight of the notional rate, between 0 and 1
end

"The share of the rule's response that reaches demand in each state: 1 in PIR and α_u in ZIR."
pass_through(m::UnconventionalPolicyModel, pir) = ifelse.(pir, 1.0, m.α_u)

# The rate that enters demand is the pass-through times the notional rate ρ + Tπ, so that the system
# of a combination of regimes is (S + CT)π = r - ρc, with c the pass-through and C = Diagonal(c).
# `regime_determinants` and `same_sign` of ../elb_coherency/ use this method.
regime_matrix(m::UnconventionalPolicyModel, P, pir) =
    private_sector_matrix(m.conventional, P) + Diagonal(pass_through(m, pir)) * rule_matrix(m.conventional, P)

"""
Every MSV solution for the transition matrix `P` and the real rate `r` in each state: inflation,
the output gap, the policy rate `i` and the notional rate `i_n`.
"""
function msv_solutions(m::UnconventionalPolicyModel, P, r)
    ρ = steady_state_rate(m.conventional)
    solutions = @NamedTuple{regimes::String, π::Vector{Float64}, x::Vector{Float64}, i::Vector{Float64}, i_n::Vector{Float64}}[]
    for pir in regime_combinations(length(r))
        A = regime_matrix(m, P, pir)
        is_singular(A) && continue
        π = A \ (r - ρ * pass_through(m, pir))
        i_n = ρ .+ rule_matrix(m.conventional, P) * π
        (i_n .>= 0) == pir || continue
        push!(solutions, (; regimes = regime_name(pir), π, x = output_gap(m.conventional, P, π), i = max.(0, i_n), i_n))
    end
    return solutions
end

"""
The condition for exactly one MSV solution for every value of the real rate, with two states and
ϕ_y = 0. `λ` is p+q-1, the autocorrelation of the real rate. The rule is active and stays active at
the bound, or it is passive and the responses in both regimes are on the same side of
`passive_rule_bound`.
"""
function unique_for_every_real_rate(m::UnconventionalPolicyModel, λ)
    requires_inflation_only_rule(m.conventional)
    above, below = m.conventional.ϕ_π, m.α_u * m.conventional.ϕ_π     # response with a slack and a binding bound
    bound = passive_rule_bound(m.conventional, λ)
    return below > 1 || (above < 1 && (above < bound || below > bound))
end

# Closed forms for an absorbing normal state (q = 1), r = ρ in it, and ϕ_y = 0

"Inflation in the steady state at the bound. It exists if ϕ_π > 1 and α_u ϕ_π < 1."
function bound_steady_state_inflation(m::UnconventionalPolicyModel)
    ρ = steady_state_rate(m.conventional)
    return -ρ * (1 - m.α_u) / (1 - m.α_u * m.conventional.ϕ_π)
end

"Inflation in the low state in (ZIR, PIR): at the bound, with zero inflation after the shock."
function trap_inflation(m::UnconventionalPolicyModel, p, r_L)
    requires_inflation_only_rule(m.conventional)
    return (r_L - m.α_u * steady_state_rate(m.conventional)) /
           (m.α_u * m.conventional.ϕ_π - passive_rule_bound(m.conventional, p))
end
