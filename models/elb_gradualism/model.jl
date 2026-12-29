# Interest-rate smoothing as a way around time inconsistency at the effective lower bound: a
# two-period New Keynesian model in which the central bank acts under discretion, following the idea
# of Nakata and Schmidt (2019), "Gradualism and liquidity traps".
#
#     x₁ = x₂ - (i₁ - π₂ - r₁)/σ,   π₁ = κx₁ + βπ₂,
#     x₂ = -(i₂ - ρ)/σ,             π₂ = κx₂,         i₁, i₂ ≥ 0.
#
# x is the output gap, π inflation, i the nominal interest rate and r₁ the efficient real rate of
# period 1. In period 2 the efficient rate is back at ρ, and from period 3 on both gaps are zero.
# Society's loss is (1/2)[π₁² + ϑx₁² + β(π₂² + ϑx₂²)]. The central bank is told to minimise in each
# period, given yesterday's rate,
#
#     (1/2)[(1-w)(πₜ² + ϑxₜ²) + w(iₜ - iₜ₋₁)²]
#
# plus β times the next period's value. w is the weight ϑ_Δi of the text, and i₀ is given.
#
# The equations, society's loss and optimal policy under commitment are those of the two-period model
# in ../elb_two_period/.

include("../elb_two_period/model.jl")

"""
The parameters. The default κ and ϑ are those of the chapter on optimal policy. They stay the same
when σ is changed here.
"""
@kwdef struct TwoPeriodGradualism
    β::Float64 = 0.99         # discount factor
    σ::Float64 = 1.0          # coefficient of relative risk aversion
    κ::Float64 = slope_and_weight(OptimalPolicyParameters()).κ
    ϑ::Float64 = slope_and_weight(OptimalPolicyParameters()).ϑ
    ρ::Float64 = -log(β)      # steady-state real rate
end

const SMOOTHING_WEIGHT = 0.02    # the weight w in the figures
const LARGE_SHOCK = -0.01        # the efficient real rate r₁ in the figures, per quarter

# 1. Outcomes and society's loss for given interest rates

"The two-period model with the parameters of `m` and the efficient real rate `r₁` in period 1."
two_period_model(m::TwoPeriodGradualism, r₁) = TwoPeriodModel(; m.β, m.σ, m.κ, m.ϑ, m.ρ, r₁)

"An outcome of the two-period model with one field for each variable and period."
by_period(s) = (; i₁ = s.i[1], i₂ = s.i[2], x₁ = s.x[1], π₁ = s.π[1], x₂ = s.x[2], π₂ = s.π[2])

"The output gap and inflation in both periods when the interest rates are `i₁` and `i₂`."
outcomes(m::TwoPeriodGradualism, i₁, i₂, r₁) = by_period(outcome(two_period_model(m, r₁), i₁, i₂))

"Society's loss, which has no smoothing term. It does not depend on the shock."
social_loss(m::TwoPeriodGradualism, s) =
    loss(two_period_model(m, 0.0), (; x = [s.x₁, s.x₂], π = [s.π₁, s.π₂]))

# 2. Discretion with a smoothing motive

"""
    carry_over(m, w) -> ν

The share of the period 1 rate gap that the central bank carries into period 2,
i₂ - ρ = ν(i₁ - ρ), with ν = w/[w + (1-w)(ϑ+κ²)/σ²].
"""
carry_over(m::TwoPeriodGradualism, w) = w / (w + (1 - w) * (m.ϑ + m.κ^2) / m.σ^2)

"""
    first_order_condition(m, w) -> (; Γr, Γi)

The coefficients of the first-order condition of period 1 when the bound does not bind,

    Γi (i₁ - ρ) = w (i₀ - ρ) + Γr (r₁ - ρ).
"""
function first_order_condition(m::TwoPeriodGradualism, w)
    (; β, σ, κ, ϑ) = m
    ν = carry_over(m, w)
    Γx = 1 + ν * (1 + κ / σ)    # σx₁ = (r₁-ρ) - Γx(i₁-ρ)
    Γπ = Γx + β * ν             # σπ₁/κ = (r₁-ρ) - Γπ(i₁-ρ)
    Γr = (1 - w) / σ^2 * (ϑ * Γx + κ^2 * Γπ)
    Γi = (1 - w) / σ^2 * (ϑ * Γx^2 + κ^2 * Γπ^2) + w + β * w * (1 - ν)
    return (; Γr, Γi)
end

"""
    gradualism(m, w; i₀, r₁) -> (; i₁, i₂, x₁, π₁, x₂, π₂)

The outcome when the central bank has the smoothing weight `w`, 0 ≤ w < 1. With w = 0 it is the
outcome under standard discretion, i₁ = max(0, r₁) and i₂ = ρ.
"""
function gradualism(m::TwoPeriodGradualism, w; i₀, r₁)
    0 <= w < 1 || throw(DomainError(w, "the smoothing weight must be at least 0 and below 1"))
    (; Γr, Γi) = first_order_condition(m, w)
    i₁ = max(0.0, m.ρ + (w * (i₀ - m.ρ) + Γr * (r₁ - m.ρ)) / Γi)
    return outcomes(m, i₁, m.ρ + carry_over(m, w) * (i₁ - m.ρ), r₁)
end

"""
The highest initial rate i₀ at which the bound binds in period 1, for 0 < w < 1. The bound binds at
no admissible initial rate if this number is negative, which is always so when r₁ ≥ 0.
"""
function highest_binding_initial_rate(m::TwoPeriodGradualism, w, r₁)
    (; Γr, Γi) = first_order_condition(m, w)
    return m.ρ + (Γr * (m.ρ - r₁) - Γi * m.ρ) / w
end

# 3. Commitment, and the weight that society would choose

"The outcome under commitment, for r₁ ≤ 0. The rate is zero in period 1."
function commitment_outcome(m::TwoPeriodGradualism, r₁)
    r₁ <= 0 || throw(DomainError(r₁, "the closed form is for an efficient rate of at most zero"))
    return by_period(commitment(two_period_model(m, r₁)))
end

"The weight at which ν = 1 - i₂ᶜ/ρ, so that a central bank that sets i₁ = 0 also sets i₂ = i₂ᶜ."
function commitment_weight(m::TwoPeriodGradualism, r₁)
    composite = (m.ϑ + m.κ^2) / m.σ^2
    ν = 1 - commitment_outcome(m, r₁).i₂ / m.ρ
    return composite * ν / (1 - ν + composite * ν)
end

"The largest weight at which the bound still binds in period 1, by bisection. For r₁ < 0 and i₀ > 0."
function largest_binding_weight(m::TwoPeriodGradualism; i₀, r₁)
    low, high = 0.0, 1.0        # the bound binds near w = 0 and is slack near w = 1
    while high - low > 1e-14
        w = (low + high) / 2
        highest_binding_initial_rate(m, w, r₁) >= i₀ ? (low = w) : (high = w)
    end
    return low
end

"""
    loss_minimising_weight(m; i₀, r₁) -> w

The weight that minimises society's loss for r₁ < 0 and i₀ > 0: the commitment weight if the bound
binds at it, and otherwise the largest weight at which the bound binds. That the loss rises beyond
that weight is a numerical result, which the tests check on a grid of weights. The rule holds at the
baseline and at plausible parameter values and can fail at extreme ones (for example β = 0.1).
"""
loss_minimising_weight(m::TwoPeriodGradualism; i₀, r₁) =
    min(commitment_weight(m, r₁), largest_binding_weight(m; i₀, r₁))
