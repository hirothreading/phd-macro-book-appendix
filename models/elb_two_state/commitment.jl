# Optimal policy under commitment in the model of model.jl, with an absorbing normal state (q = 1).
#
# The economy is in the low state in period 0. A crisis of n periods has the low state in periods
# 0, ..., n-1, and the real rate recovers in period n. With the interest rate substituted out, the
# bound is xₜ ≤ (1-α₁) Eₜxₜ₊₁ + (Eₜπₜ₊₁ + rₜ)/σ. With multipliers ξₜ on the Phillips curve and ζₜ on the
# bound, the first-order conditions after every history are
#
#     πₜ = ξₜ - (1-α₂)ξₜ₋₁ + ζₜ₋₁/(βσ),
#     ϑxₜ = -κξₜ - ζₜ + (1-α₁)ζₜ₋₁/β,
#     ζₜ ≥ 0, iₜ ≥ 0, ζₜiₜ = 0,        ξ₋₁ = ζ₋₁ = 0.
#
# The probabilities of the histories cancel. The method follows the appendix of Eggertsson and
# Woodford (2003). There is a final date, by which the crisis has ended with certainty.
#
# 1. After the recovery there is no uncertainty, and the problem is that of
#    ../elb_perfect_foresight/ with the multipliers inherited from the last period of the crisis. For
#    given binding periods, x and π in the period of the recovery are affine in these multipliers.
# 2. In the crisis, a period is known by the time since the start. Going backwards from the final
#    date, x, π, ξ and ζ in each period are affine in the multipliers of the period before.
# 3. The multipliers of the crisis follow forwards from ξ₋₁ = ζ₋₁ = 0. They decide in which periods
#    the bound binds after each date of recovery. Repeat until these periods no longer change.

include("model.jl")
include("../elb_perfect_foresight/model.jl")   # the continuation once the real rate has recovered

"""
A solution under commitment. In the vectors of `low` the first element is period 0, and period t is
reached if the crisis is not over by then. `recovery[n]` is the path from period n on after a crisis
of n periods. `continuation[n]` is the probability that a crisis that has lasted n periods goes on.
"""
struct CommitmentPlan
    m::TwoStateModel
    continuation::Vector{Float64}
    low::@NamedTuple{x::Vector{Float64}, π::Vector{Float64}, i::Vector{Float64}, ξ::Vector{Float64}, ζ::Vector{Float64}}
    recovery::Vector
end

"""
    commitment_plan(m; final_date = 400, continuation, cost_push = 0) -> CommitmentPlan

Optimal policy under commitment from period 0 on. The crisis is over by period `final_date` with
certainty; until then it goes on with probability `m.p`. Another vector of probabilities can be given
as `continuation`: its last element must be zero, and `[1, 1, 0]` is a crisis that is known to last
for three periods. `cost_push` is added to the right-hand side of the Phillips curve while the crisis
lasts.

The result satisfies all first-order conditions after every history up to the final date. Among plans
whose multipliers do not explode, it is the optimum and the only one, because the loss is strictly
convex and the constraints are linear. If the search for the binding periods does not settle, the
function stops with an error.
"""
function commitment_plan(m::TwoStateModel; final_date = 400, continuation = [fill(m.p, final_date - 1); 0.0],
                         cost_push = 0.0)
    m.q == 1 || error("The solution under commitment is for an absorbing normal state, q = 1.")
    continuation[end] == 0 || error("The crisis must end with certainty: the last probability must be 0.")
    S = length(continuation)
    low_binding = trues(S)
    recovery_binding = [falses(0) for _ in 1:S]     # which of the periods from the recovery on bind
    responses = Dict{BitVector,Matrix{Float64}}()
    for _ in 1:200
        after = [get!(() -> recovery_response(m, b), responses, b) for b in recovery_binding]
        low = crisis_given_binding(m, continuation, low_binding, after; cost_push)
        recovery = [commitment_path(m; ξ_prev = low.ξ[n], ζ_prev = low.ζ[n]) for n in 1:S]
        new_recovery_binding = [path.binding[1:something(findlast(path.binding), 0)] for path in recovery]
        new_low_binding = [low_binding[t] ? low.ζ[t] >= -1e-13 : low.i[t] < -1e-13 for t in 1:S]
        if new_low_binding == low_binding && new_recovery_binding == recovery_binding
            return CommitmentPlan(m, continuation, low, recovery)
        end
        low_binding, recovery_binding = BitVector(new_low_binding), new_recovery_binding
    end
    error("The search for the periods in which the bound binds did not settle for $m.")
end

"""
The matrix R of (x, π) = R (ξ₋, ζ₋, 1) in the period of the recovery, given the multipliers (ξ₋, ζ₋)
of the period before and given that the bound binds in the periods in which `binding` is true.
"""
function recovery_response(m, binding)
    first_period(ξ_prev, ζ_prev) = (path = path_given_binding(m, Float64[], [binding; false]; ξ_prev, ζ_prev);
                                    [path.x[1], path.π[1]])
    constant = first_period(0, 0)
    return [first_period(1, 0) - constant first_period(0, 1) - constant constant]
end

"""
The matrix R of (x, π, ξ, ζ) = R (ξ₋, ζ₋, 1) in a period of the crisis, where (ξ₋, ζ₋) are the
multipliers of the period before. `expected` is the same matrix for the expected x and π of the next
period, as a function of this period's multipliers.
"""
function crisis_response(m, expected, binding; cost_push = 0.0)
    (; β, σ, κ, ϑ, α₁, α₂, r_L) = m
    Ex, Eπ = expected[1, :], expected[2, :]
    demand = (1 - α₁) * Ex + Eπ / σ       # xₜ at i = 0, without r_L/σ
    supply = β * (1 - α₂) * Eπ
    left = [-κ 1 -supply[1] -supply[2]                          # Phillips curve
            (binding ? [1 0 -demand[1] -demand[2]] : [0 0 0 1]) # i = 0, or ζ = 0
            0 1 -1 0                                            # condition for π
            ϑ 0 κ 1]                                            # condition for x
    right = [0 0 supply[3]+cost_push
             0 0 (binding ? demand[3] + r_L / σ : 0)
             -(1-α₂) 1/(β*σ) 0
             0 (1-α₁)/β 0]
    return left \ right
end

"The path while the crisis lasts, given the binding periods and the response `after` each recovery."
function crisis_given_binding(m, continuation, binding, after; cost_push = 0.0)
    S = length(continuation)
    expected, response = Vector{Matrix{Float64}}(undef, S), Vector{Matrix{Float64}}(undef, S)
    for t in S:-1:1
        expected[t] = (1 - continuation[t]) * after[t]
        t < S && (expected[t] += continuation[t] * response[t+1][1:2, :])
        response[t] = crisis_response(m, expected[t], binding[t]; cost_push)
    end
    x, π, i, ξ, ζ = (zeros(S) for _ in 1:5)
    ξ_prev = ζ_prev = 0.0
    for t in 1:S
        x[t], π[t], ξ[t], ζ[t] = response[t] * [ξ_prev, ζ_prev, 1]
        binding[t] || (ζ[t] = 0)          # exactly, not up to rounding
        Ex, Eπ = expected[t] * [ξ[t], ζ[t], 1]
        i[t] = binding[t] ? 0.0 : implied_rate(m, m.r_L, x[t], Ex, Eπ)
        ξ_prev, ζ_prev = ξ[t], ζ[t]
    end
    return (; x, π, i, ξ, ζ)
end

"""
    extra_periods(plan) -> Vector{Int}

The number of periods in which the bound still binds after the real rate has recovered. Element n is
for a crisis of n periods.
"""
extra_periods(plan::CommitmentPlan) = [count(path.binding) for path in plan.recovery]

"The expected value of `extra_periods` in period 0, when nobody knows how long the crisis will last."
function expected_extra_periods(plan::CommitmentPlan)
    survival = cumprod([1; plan.continuation[1:end-1]])
    return sum(survival .* (1 .- plan.continuation) .* extra_periods(plan))
end

"""
    realised_path(plan, crisis; periods) -> (; r, x, π, i, ξ, ζ)

The path under commitment if the crisis lasts for `crisis` periods. The first element is period 0.
"""
function realised_path(plan::CommitmentPlan, crisis; periods = crisis + 10)
    1 <= crisis <= length(plan.recovery) || error("The crisis must last between 1 and $(length(plan.recovery)) periods.")
    (; m, low) = plan
    after = commitment_path(m; ξ_prev = low.ξ[crisis], ζ_prev = low.ζ[crisis], periods = max(periods - crisis, 1))
    joined(name) = [low[name][1:crisis]; after[name]][1:periods]
    r = [t <= crisis ? m.r_L : steady_state_rate(m) for t in 1:periods]
    return (; r, x = joined(:x), π = joined(:π), i = joined(:i), ξ = joined(:ξ), ζ = joined(:ζ))
end

"The expected discounted loss from period 0 on."
function expected_loss(plan::CommitmentPlan)
    (; m, continuation, low, recovery) = plan
    total, probability = 0.0, 1.0          # of being in the crisis in period n-1
    for n in eachindex(continuation)
        total += probability * m.β^(n - 1) * (low.π[n]^2 + m.ϑ * low.x[n]^2) / 2
        total += probability * (1 - continuation[n]) * m.β^n * loss(m, recovery[n])
        probability *= continuation[n]
    end
    return total
end
