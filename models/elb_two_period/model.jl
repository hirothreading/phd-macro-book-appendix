# Monetary policy at the effective lower bound in a two-period New Keynesian model: optimal policy
# under discretion and under commitment, and interest rate rules.
#
#     x₁ = x₂ - (i₁ - π₂ - r₁)/σ,   π₁ = κx₁ + βπ₂,
#     x₂ = -(i₂ - ρ)/σ,             π₂ = κx₂,         i₁, i₂ ≥ 0.
#
# x is the output gap, π inflation, i the nominal interest rate and r₁ the efficient real rate of
# period 1. In period 2 the efficient rate is back at ρ, and from period 3 on the economy is in the
# steady state with zero inflation. The loss is (1/2)[π₁² + ϑx₁² + β(π₂² + ϑx₂²)].

using LinearAlgebra

include("../nk_optimal_policy/model.jl")   # for the slope and the weight in the loss function

"""
The parameters and the shock. The default κ and ϑ are those of the chapter on optimal policy. They
stay the same when σ is changed here.
"""
@kwdef struct TwoPeriodModel
    β::Float64 = 0.99       # discount factor
    σ::Float64 = 1.0        # coefficient of relative risk aversion
    κ::Float64 = slope_and_weight(OptimalPolicyParameters()).κ
    ϑ::Float64 = slope_and_weight(OptimalPolicyParameters()).ϑ
    ρ::Float64 = -log(β)    # steady-state real rate, per quarter
    r₁::Float64 = -0.01     # efficient real rate in period 1, per quarter
end

# 1. Outcomes and losses for given interest rates

"The interest rate, the output gap and inflation in both periods when the interest rates are `i₁` and `i₂`."
function outcome(m::TwoPeriodModel, i₁, i₂)
    (; β, σ, κ, ρ, r₁) = m
    x₂ = -(i₂ - ρ) / σ
    π₂ = κ * x₂
    x₁ = x₂ - (i₁ - π₂ - r₁) / σ
    π₁ = κ * x₁ + β * π₂
    return (; i = [i₁, i₂], x = [x₁, x₂], π = [π₁, π₂])
end

"The loss of each period, the second one discounted to period 1."
period_losses(m::TwoPeriodModel, s) = [1, m.β] .* (s.π .^ 2 .+ m.ϑ .* s.x .^ 2) ./ 2

"The loss over both periods."
loss(m::TwoPeriodModel, s) = sum(period_losses(m, s))

"""
    promise_effects(m) -> (; η_x, η_π, η_L, η_r)

What a promise of a higher output gap in period 2 does while the interest rate of period 1 is fixed.
One unit of x₂ raises x₁ by `η_x` and π₁ by `η_π`, and `η_L` is the second derivative of the loss
with respect to x₂. `η_r` is the share of the shortfall -r₁ by which optimal policy under
commitment lowers i₂ below ρ, if the bound allows it.
"""
function promise_effects(m::TwoPeriodModel)
    (; β, σ, κ, ϑ) = m
    η_x = 1 + κ / σ
    η_π = κ * (1 + β + κ / σ)
    η_L = ϑ * η_x^2 + η_π^2 + β * (ϑ + κ^2)
    return (; η_x, η_π, η_L, η_r = (ϑ * η_x + κ * η_π) / η_L)
end

# 2. Optimal policy

"""
Optimal policy under discretion. In each period the central bank takes the future as given and sets
the interest rate to the efficient rate, or to zero if that is negative.
"""
discretion(m::TwoPeriodModel) = outcome(m, max(0, m.r₁), m.ρ)

"""
Optimal policy under commitment. If r₁ < 0, the bound binds in period 1 and i₂ = max(0, ρ + η_r r₁).
"""
function commitment(m::TwoPeriodModel)
    m.r₁ >= 0 && return outcome(m, m.r₁, m.ρ)
    return outcome(m, 0.0, max(0, m.ρ + promise_effects(m).η_r * m.r₁))
end

"The efficient real rate of period 1 below which the bound binds in both periods under commitment."
two_period_bound_threshold(m::TwoPeriodModel) = -m.ρ / promise_effects(m).η_r

"""
    multipliers(m, s) -> (; ξ, ζ)

The multipliers of the commitment problem at the outcome `s`: ξ on the Phillips curve and ζ on the
constraint xₜ ≤ xₜ₊₁ + (πₜ₊₁ + rₜ)/σ, which is iₜ ≥ 0, each in both periods.
"""
function multipliers(m::TwoPeriodModel, s)
    (; β, σ, κ, ϑ) = m
    ξ₁ = s.π[1]
    ζ₁ = -ϑ * s.x[1] - κ * ξ₁
    ξ₂ = s.π[2] + ξ₁ - ζ₁ / (β * σ)
    ζ₂ = -ϑ * s.x[2] - κ * ξ₂ + ζ₁ / β
    return (; ξ = [ξ₁, ξ₂], ζ = [ζ₁, ζ₂])
end

"""
    promise_costs_and_benefits(m, i₂) -> (; cost, benefit)

With i₁ = 0, the loss in period 2 that a marginally lower `i₂` causes and the loss in period 1 that
it saves. The derivative of the loss with respect to i₂ is `benefit - cost`.
"""
function promise_costs_and_benefits(m::TwoPeriodModel, i₂)
    (; β, σ, κ, ϑ) = m
    (; η_x, η_π) = promise_effects(m)
    (; x, π) = outcome(m, 0.0, i₂)
    return (; cost = β * (ϑ + κ^2) * x[2] / σ, benefit = -(ϑ * η_x * x[1] + η_π * π[1]) / σ)
end

# 3. Interest rate rules
#
# Every rule sets iₜ = max(0, nₜ), where nₜ is the notional rate. The intercept is the efficient
# real rate rₜ. The economy is in the steady state with zero inflation before period 1.

"The truncated Taylor rule: nₜ = rₜ + ϕ_π πₜ."
@kwdef struct TaylorRule
    ϕ_π::Float64 = 1.5
end

"Inertia in the actual interest rate: nₜ = (1-ρ_i)(rₜ + ϕ_π πₜ) + ρ_i iₜ₋₁, with i₀ = `i₀`."
@kwdef struct InertialRule
    ϕ_π::Float64 = 1.5
    ρ_i::Float64 = 0.5
    i₀::Float64
end

"Inertia in the notional interest rate: nₜ = (1-ρ_i)(rₜ + ϕ_π πₜ) + ρ_i nₜ₋₁, with n₀ = `n₀`."
@kwdef struct NotionalInertialRule
    ϕ_π::Float64 = 1.5
    ρ_i::Float64 = 0.5
    n₀::Float64
end

"A target for the log price level p: nₜ = rₜ + ϕ_pl(pₜ - p*). The price level starts on target."
@kwdef struct PriceLevelRule
    ϕ_pl::Float64 = 1.5
end

"""
The rule of Reifschneider and Williams (2000): nₜ = rₜ + ϕ_π πₜ - α_z Zₜ. Zₜ is the sum of all past
deviations of the interest rate from the Taylor rule, iₛ - (rₛ + ϕ_π πₛ), and Z₁ = 0.
"""
@kwdef struct ReifschneiderWilliamsRule
    ϕ_π::Float64 = 1.5
    α_z::Float64 = 0.5
end

"""
    notional_rates(rule, m, s) -> [n₁, n₂]

The rates that the rule asks for in each period at the outcome `s`, before the bound is imposed.
"""
notional_rates(rule::TaylorRule, m, s) = [m.r₁, m.ρ] + rule.ϕ_π * s.π

function notional_rates(rule::InertialRule, m, s)
    (; ϕ_π, ρ_i, i₀) = rule
    return (1 - ρ_i) * ([m.r₁, m.ρ] + ϕ_π * s.π) + ρ_i * [i₀, s.i[1]]
end

function notional_rates(rule::NotionalInertialRule, m, s)
    (; ϕ_π, ρ_i, n₀) = rule
    target = [m.r₁, m.ρ] + ϕ_π * s.π
    n₁ = (1 - ρ_i) * target[1] + ρ_i * n₀
    return [n₁, (1 - ρ_i) * target[2] + ρ_i * n₁]
end

notional_rates(rule::PriceLevelRule, m, s) = [m.r₁, m.ρ] + rule.ϕ_pl * cumsum(s.π)

function notional_rates(rule::ReifschneiderWilliamsRule, m, s)
    (; ϕ_π, α_z) = rule
    taylor = [m.r₁, m.ρ] + ϕ_π * s.π
    return taylor - α_z * [0, s.i[1] - taylor[1]]
end

"""
    rule_system(rule, m) -> (g, G)

The notional rates as a function of the two interest rates, n = g + Gi. The function is linear, so
its value at three points gives the coefficients.
"""
function rule_system(rule, m::TwoPeriodModel)
    n(i₁, i₂) = notional_rates(rule, m, outcome(m, i₁, i₂))
    g = n(0.0, 0.0)
    return g, [n(1.0, 0.0) - g n(0.0, 1.0) - g]
end

"The combinations of regimes: whether the interest rate is positive in period 1 and in period 2."
const REGIMES = [(false, true), (true, true), (false, false), (true, false)]

"""
    rule_equilibria(rule, m) -> vector of outcomes

Every equilibrium under the rule. For each combination of regimes, i = max(0, g + Gi) is a linear
system. Its solution is an equilibrium if the rule asks for a non-negative rate in the periods in
which the interest rate is taken to be positive, and for a rate of at most zero in the others. If
the rule asks for exactly zero, two combinations have the same solution, which is listed once.
"""
function rule_equilibria(rule, m::TwoPeriodModel; tolerance = 1e-14)
    g, G = rule_system(rule, m)
    solutions = []
    for positive in REGIMES
        D = Diagonal(collect(positive))
        abs(det(I - D * G)) < 1e-12 && continue
        i = (I - D * G) \ (D * g) .+ 0.0      # no negative zeros
        notional = g + G * i
        all(ifelse.(positive, notional, -notional) .>= -tolerance) || continue
        any(s -> isapprox(s.i, i; atol = 1e-10), solutions) || push!(solutions, outcome(m, i...))
    end
    return solutions
end

"The equilibrium under the rule. An error if there is none or more than one."
rule_equilibrium(rule, m::TwoPeriodModel) = only(rule_equilibria(rule, m))

"""
The determinants of the linear systems of all combinations of regimes. There is exactly one
equilibrium for every value of g if and only if they have the same sign.
"""
rule_determinants(rule, m::TwoPeriodModel) =
    [det(I - Diagonal(collect(positive)) * rule_system(rule, m)[2]) for positive in REGIMES]

"""
The coefficient α_z with which the Reifschneider-Williams rule gives the outcome of commitment, as
long as the bound binds in period 1 only. It does not depend on the size of the shock.
"""
function commitment_coefficient(m::TwoPeriodModel; ϕ_π = 1.5)
    (; σ, κ) = m
    (; η_π, η_r) = promise_effects(m)
    return (σ + ϕ_π * κ) * η_r / (σ + ϕ_π * (κ - η_π * η_r))
end

# 4. The comparison of rules in the figure and in the table

"""
The efficient real rate of period 1 in the comparison of rules, per quarter. It is lower than the
default because with r₁ = -0.01 the inertial rules start from i₀ = ρ and just reach zero.
"""
const RULES_SHOCK = -0.015

"The rules that are compared, with their names."
function compared_rules(m::TwoPeriodModel)
    return ["Taylor rule" => TaylorRule(),
            "Price-level targeting" => PriceLevelRule(),
            "Inertia, actual rate" => InertialRule(; i₀ = m.ρ),
            "Inertia, notional rate" => NotionalInertialRule(; n₀ = m.ρ),
            "Reifschneider-Williams" => ReifschneiderWilliamsRule()]
end
