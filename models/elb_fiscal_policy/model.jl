# Government spending in the three-equation New Keynesian model with a lower bound on the interest
# rate, and the spending multiplier when the economy is and is not at the bound.
#
# Spending gₜ = (Gₜ - G)/Y is the deviation from its steady state as a share of steady-state output.
# It is exogenous to the household and paid for with lump-sum taxes. Output is Yₜ = Cₜ + Gₜ, so
#   efficient output:     ŷₜᵉ = ψ_yg gₜ,
#   output:               ŷₜ = xₜ + ψ_yg gₜ,
#   efficient real rate:  rₜᵉ = rₜ⁰ - σ(1 - ψ_yg)(Eₜgₜ₊₁ - gₜ),
# where rₜ⁰ is the efficient rate when spending is not expected to change. The equations for the
# output gap xₜ, inflation and the interest rate are those of ../elb_coherency/model.jl with this rₜᵉ.

include("../elb_coherency/model.jl")

"""
The New Keynesian model `nk` and the two parameters of labour supply and technology that decide how
efficient output responds to spending.

If spending is zero in the steady state, σ is the coefficient of relative risk aversion. If it is a
share s_g of output, every equation holds with that coefficient divided by 1 - s_g in place of σ,
also in the slope κ. `nk.σ` is this ratio.
"""
@kwdef struct FiscalPolicyModel
    nk::NewKeynesianModel = NewKeynesianModel()
    φ::Float64 = 5.0     # inverse Frisch elasticity
    α::Float64 = 0.25    # one minus the elasticity of output with respect to labour
end

"The model with the flatter Phillips curve and the lower elasticity of intertemporal substitution."
flatter_model() = FiscalPolicyModel(; nk = NewKeynesianModel(; σ = 2.0, κ = 0.02))

# 1. The model with any path of spending

"The response ψ_yg of efficient output to spending, between zero and one."
efficient_output_response(m) = m.nk.σ / (m.nk.σ + (m.φ + m.α) / (1 - m.α))

"The efficient real rate rₜᵉ, given the rate `r⁰` at constant spending and expected growth Eₜgₜ₊₁ - gₜ."
efficient_real_rate(m, r⁰, expected_growth) =
    r⁰ - m.nk.σ * (1 - efficient_output_response(m)) * expected_growth

"Output, in deviation from the steady state, for the output gap x and spending g."
output(m, x, g) = x + efficient_output_response(m) * g

# 2. Spending that depends on the state of a Markov chain

"The efficient real rate in each state when spending is `g[j]` in state j."
state_real_rates(m, P, r⁰, g) = efficient_real_rate.(Ref(m), r⁰, P * g - g)

"""
    spending_solutions(m, P, r⁰, g) -> vector of (; regimes, π, x, i, y)

Every MSV solution when the real rate at constant spending is `r⁰[j]` and spending is `g[j]` in state j.
"""
function spending_solutions(m, P, r⁰, g)
    return [(; s..., y = output.(Ref(m), s.x, g)) for s in msv_solutions(m.nk, P, state_real_rates(m, P, r⁰, g))]
end

"""
    output_response(m, P, pir, dg)

The response of output in each state to a small change `dg` of spending in each state. `pir` says
which states have a positive interest rate; the change is small enough not to alter that.
"""
function output_response(m, P, pir, dg)
    dr = state_real_rates(m, P, zero(dg), dg)
    dπ = regime_matrix(m.nk, P, pir) \ dr
    return output.(Ref(m), output_gap(m.nk, P, dπ), dg)
end

# 3. Closed forms: spending changes in the low state only, and the normal state is absorbing (q = 1)

"""
The spending multiplier dY/dG in the low state when the interest rate is zero there. It is above one
if θ > 1, the trap driven by fundamentals, and below ψ_yg if θ < 1, the trap driven by confidence.
"""
function multiplier_at_bound(m, p)
    θ = slope_ratio(m.nk, p)
    return 1 + (1 - efficient_output_response(m)) / (θ - 1)
end

"""
The spending multiplier dY/dG in the low state when the interest rate is positive there and follows
the rule. It lies between ψ_yg and one for an active rule.
"""
function multiplier_away_from_bound(m, p)
    (; β, σ, κ, ϕ_π, ϕ_y) = m.nk
    ψ_yg = efficient_output_response(m)
    return ψ_yg + (1 - ψ_yg) * σ * (1 - p) / (σ * (1 - p) + ϕ_y + κ * (ϕ_π - p) / (1 - β * p))
end

"""
Spending in the low state at which the rule asks for an interest rate of exactly zero there, when the
real rate at constant spending is `r_L` and inflation is zero in the normal state. If θ > 1, more
spending than this takes the economy off the bound. If θ < 1, a solution exists only with at least
this much.
"""
function threshold_spending(m, p, r_L)
    gain = efficient_real_rate(m, 0.0, -(1 - p))    # what one unit of spending adds to the efficient rate
    return (lowest_real_rate(m.nk, p, "PIR") - r_L) / gain
end
