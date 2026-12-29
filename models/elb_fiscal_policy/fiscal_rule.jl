# Government spending that follows a rule, and the number of minimum state variable (MSV) solutions
# of the New Keynesian model with a lower bound on the interest rate.
#
#   Growth rule:  gₜ₊₁ - gₜ = ψ_π πₜ,
#   level rule:   gₜ = ψ_π πₜ.
#
# Spending matters for the output gap, inflation and the interest rate only through its expected
# growth, which moves the efficient real rate (model.jl). Under the growth rule that is
#   rₜᵉ = rₜ⁰ - ϕ_g πₜ,  ϕ_g = σ(1 - ψ_yg)ψ_π,
# so the state variables of xₜ, πₜ and iₜ are those of rₜ⁰ alone, and the MSV solutions are found as in
# ../elb_coherency/model.jl. The level of spending accumulates past inflation and is known one
# period ahead. Output depends on it, the output gap does not.

include("model.jl")

"The rule gₜ₊₁ - gₜ = ψ_π πₜ."
struct GrowthRule
    ψ_π::Float64
end

"The rule gₜ = ψ_π πₜ."
struct LevelRule
    ψ_π::Float64
end

"The model `policy` with spending that follows `rule`."
@kwdef struct SpendingRuleModel{R}
    policy::FiscalPolicyModel = FiscalPolicyModel()
    rule::R
end

# 1. The linear system of each combination of regimes, Sπ + i = r⁰ with i = ρ + Tπ in PIR, i = 0 in ZIR

"Expected growth of spending in each state is this matrix times inflation in each state."
growth_matrix(rule::GrowthRule, P) = rule.ψ_π * Matrix(I, size(P))
growth_matrix(rule::LevelRule, P) = rule.ψ_π * (P - I)

"The fall of the efficient real rate when spending is expected to grow by one unit."
growth_effect(m::FiscalPolicyModel) = m.nk.σ * (1 - efficient_output_response(m))

steady_state_rate(m::SpendingRuleModel) = steady_state_rate(m.policy.nk)
private_sector_matrix(m::SpendingRuleModel, P) =
    private_sector_matrix(m.policy.nk, P) + growth_effect(m.policy) * growth_matrix(m.rule, P)
rule_matrix(m::SpendingRuleModel, P) = rule_matrix(m.policy.nk, P)
output_gap(m::SpendingRuleModel, P, π) = output_gap(m.policy.nk, P, π)

# With these four methods, msv_solutions, regime_determinants and same_sign apply to the model.

# 2. Closed forms for the growth rule when the normal state is absorbing, r⁰ = ρ in it, and ϕ_y = 0

"""
The response ϕ_g of the efficient real rate to inflation, with the sign changed. Under a locally
determinate policy with ϕ_π + ϕ_g > 1 a model with two states has exactly one MSV solution for every
value of the real rate, whatever the transition probabilities, if and only if ϕ_g > 1.
"""
efficient_rate_response(m::SpendingRuleModel{GrowthRule}) = growth_effect(m.policy) * m.rule.ψ_π

"The response ψ_π of spending growth at which ϕ_g takes the value `ϕ_g`."
required_response(m::FiscalPolicyModel, ϕ_g) = ϕ_g / growth_effect(m)

"""
The number ϕ̄_π = p(1-θ). If ϕ_g is above it, there is one solution for every real rate, given the
regime in the normal state. It is below one, and negative if θ > 1.
"""
persistence_with_sticky_prices(m::FiscalPolicyModel, p) = p * (1 - slope_ratio(m.nk, p))

"Inflation in the absorbing normal state. The ZIR solution exists if ϕ_g < 1 < ϕ_π + ϕ_g."
normal_state_inflation(m::SpendingRuleModel{GrowthRule}, regime) =
    regime == "PIR" ? 0.0 : -steady_state_rate(m) / (1 - efficient_rate_response(m))

"""
    low_state_inflation(m, p, r_L, low, normal)

Inflation in the low state for given regimes, as in ../elb_coherency/model.jl. `r_L` is the real rate
at constant spending. Whether the regimes are consistent with it is for `lowest_real_rate` to say.
"""
function low_state_inflation(m::SpendingRuleModel{GrowthRule}, p, r_L, low, normal)
    requires_inflation_only_rule(m.policy.nk)
    slope = efficient_rate_response(m) - persistence_with_sticky_prices(m.policy, p)
    rate = r_L + (1 - persistence_with_sticky_prices(m.policy, p)) * normal_state_inflation(m, normal)
    return low == "PIR" ? (rate - steady_state_rate(m)) / (m.policy.nk.ϕ_π + slope) : rate / slope
end

"The real rate at constant spending at which the rule asks for an interest rate of exactly zero in the low state."
function lowest_real_rate(m::SpendingRuleModel{GrowthRule}, p, normal)
    requires_inflation_only_rule(m.policy.nk)
    persistence = persistence_with_sticky_prices(m.policy, p)
    kink = -steady_state_rate(m) / m.policy.nk.ϕ_π
    return (efficient_rate_response(m) - persistence) * kink - (1 - persistence) * normal_state_inflation(m, normal)
end

# 3. The path of spending

"Spending in each period, from the path of inflation and the level `g₀` in the first period."
spending_path(rule::GrowthRule, inflation; g₀ = 0.0) = g₀ .+ rule.ψ_π .* [0; cumsum(inflation)[1:end-1]]
