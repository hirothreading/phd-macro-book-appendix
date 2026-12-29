# Forward guidance in the New Keynesian model, with and without discounting of the future: the
# effect of an announced change in the interest rate, and optimal policy under commitment in a
# model of three periods with a lower bound on the interest rate.
#
#     xₜ = (1-α₁)Eₜxₜ₊₁ - (iₜ - Eₜπₜ₊₁ - rₜ)/σ
#     πₜ = β(1-α₂)Eₜπₜ₊₁ + κxₜ
#
# α₁ = α₂ = 0 is the standard model. There is no uncertainty here once the announcement is made,
# so expected values are actual future values.

using LinearAlgebra

include("../nk_optimal_policy/model.jl")   # for κ and ϑ

"The parameters. κ and ϑ are those of the chapter on optimal policy; they do not change with σ here."
@kwdef struct DiscountingModel
    β::Float64 = 0.99     # discount factor
    σ::Float64 = 1.0      # coefficient of relative risk aversion
    κ::Float64 = slope_and_weight(OptimalPolicyParameters()).κ    # slope of the Phillips curve
    ϑ::Float64 = slope_and_weight(OptimalPolicyParameters()).ϑ    # weight of the output gap in the loss
    α₁::Float64 = 0.0     # discounting of the expected output gap
    α₂::Float64 = 0.0     # discounting of expected inflation in the Phillips curve
end

"The real interest rate in the steady state with zero inflation, ρ."
steady_state_rate(m::DiscountingModel) = -log(m.β)

# 1. Announcements

"The matrix A of zₜ = A zₜ₊₁ + b(rₜ - iₜ), where z = (x, π)."
function expectations_matrix(m::DiscountingModel)
    (; β, σ, κ, α₁, α₂) = m
    return [1-α₁ 1/σ; κ*(1-α₁) β*(1-α₂)+κ/σ]
end

"The vector b of zₜ = A zₜ₊₁ + b(rₜ - iₜ): the effect of the interest rate in the same period."
impact_vector(m::DiscountingModel) = [1, m.κ] / m.σ

"""
    paths(m, i, r) -> (; x, π)

The output gap and inflation for given paths of the interest rate and the natural real rate. After
the last period both variables are zero. Solved backwards from there.
"""
function paths(m::DiscountingModel, i, r)
    A, b = expectations_matrix(m), impact_vector(m)
    x, π = zeros(length(i)), zeros(length(i))
    z = zeros(2)
    for t in reverse(eachindex(i))
        z = A * z + b * (r[t] - i[t])
        x[t], π[t] = z
    end
    return (; x, π)
end

"""
    announced_cut(m, k; cut, periods = k) -> (; i, x, π)

The central bank announces in period 1 that the interest rate will be `ρ - cut` in period `k` and
ρ in every other period.
"""
function announced_cut(m::DiscountingModel, k; cut, periods = k)
    ρ = steady_state_rate(m)
    i = [t == k ? ρ - cut : ρ for t in 1:periods]
    return (; i, paths(m, i, fill(ρ, periods))...)
end

"""
The two roots of the characteristic equation of A,

    λ² - [1 - α₁ + β(1-α₂) + κ/σ]λ + β(1-α₁)(1-α₂) = 0,

the larger one first. Both are real and not negative.
"""
function roots(m::DiscountingModel)
    (; β, σ, κ, α₁, α₂) = m
    trace, determinant = 1 - α₁ + β * (1 - α₂) + κ / σ, β * (1 - α₁) * (1 - α₂)
    root = sqrt(trace^2 - 4determinant)
    return ((trace + root) / 2, (trace - root) / 2)
end

"""
    response(m, j; cut) -> (; x, π)

The closed form of the output gap and inflation `j` periods before the announced cut takes place.
"""
function response(m::DiscountingModel, j; cut)
    (; β, σ, κ, α₂) = m
    λ₁, λ₂ = roots(m)
    d = β * (1 - α₂)
    x = ((λ₁ - d) * λ₁^j + (d - λ₂) * λ₂^j) / (λ₁ - λ₂)
    π = κ * (λ₁^(j + 1) - λ₂^(j + 1)) / (λ₁ - λ₂)
    return (; x = cut / σ * x, π = cut / σ * π)
end

"Whether the effect of an announced cut goes to zero as the cut moves into the future: the larger root is below one."
effect_dies_out(m::DiscountingModel) = m.α₁ * (1 - m.β * (1 - m.α₂)) > m.κ / m.σ

# 2. Optimal policy with a lower bound of zero

"The loss, the sum of βᵗ⁻¹(πₜ² + ϑxₜ²)/2 over the periods."
loss(m::DiscountingModel, x, π) = sum(m.β^(t - 1) * (π[t]^2 + m.ϑ * x[t]^2) / 2 for t in eachindex(x))

"""
    discretion(m, r) -> (; i, x, π)

Optimal policy when the central bank cannot commit itself. It takes the future as given and closes
the gaps if it can. Solved backwards, it sets x = π = 0 or, if that needs a negative rate, i = 0.
This holds when no period with a negative natural rate follows a period with a positive one.
"""
function discretion(m::DiscountingModel, r)
    issorted(r) || error("the natural rate must not fall over time")
    i = max.(0, r)
    return (; i, paths(m, i, r)...)
end

"""
    commitment(m, r) -> (; i, x, π, ξ, ζ)

Optimal policy when the central bank commits itself in period 1 to the interest rates of all
periods in `r`; afterwards both gaps are zero. The Lagrangian is the sum of βᵗ⁻¹ times

    -(πₜ² + ϑxₜ²)/2 + ξₜ[πₜ - κxₜ - β(1-α₂)πₜ₊₁] + ζₜ[(1-α₁)xₜ₊₁ + (πₜ₊₁ + rₜ)/σ - xₜ],

and the first-order conditions, with ξ₀ = ζ₀ = 0, are

    πₜ = ξₜ - (1-α₂)ξₜ₋₁ + ζₜ₋₁/(βσ),
    ϑxₜ = -κξₜ - ζₜ + (1-α₁)ζₜ₋₁/β.

In each period either iₜ = 0 or ζₜ = 0. The function solves the linear system of every combination
and returns the one with iₜ ≥ 0 and ζₜ ≥ 0 in all periods. The loss is strictly convex and the
constraints are linear, so there is one solution.
"""
function commitment(m::DiscountingModel, r)
    solutions = [s for s in commitment_candidates(m, r) if all(>=(-1e-12), [s.i; s.ζ])]
    isempty(solutions) && error("no combination of regimes satisfies the conditions")
    return first(solutions)
end

"The solution of the first-order conditions for every combination of periods in which the bound binds."
function commitment_candidates(m::DiscountingModel, r)
    (; β, σ, κ, ϑ, α₁, α₂) = m
    T = length(r)
    x, π, ξ, ζ, i = (T * n .+ (1:T) for n in 0:4)       # positions in the vector of unknowns
    M, c = zeros(5T, 5T), zeros(5T)
    for t in 1:T
        is_curve, phillips, foc_π, foc_x = x[t], π[t], ξ[t], ζ[t]
        M[is_curve, x[t]], M[is_curve, i[t]], c[is_curve] = 1, 1 / σ, r[t] / σ
        M[phillips, π[t]], M[phillips, x[t]] = 1, -κ
        M[foc_π, π[t]], M[foc_π, ξ[t]] = 1, -1
        M[foc_x, x[t]], M[foc_x, ξ[t]], M[foc_x, ζ[t]] = ϑ, κ, 1
        if t < T
            M[is_curve, x[t+1]], M[is_curve, π[t+1]] = -(1 - α₁), -1 / σ
            M[phillips, π[t+1]] = -β * (1 - α₂)
        end
        if t > 1
            M[foc_π, ξ[t-1]], M[foc_π, ζ[t-1]] = 1 - α₂, -1 / (β * σ)
            M[foc_x, ζ[t-1]] = -(1 - α₁) / β
        end
    end
    return map(Iterators.product(fill((true, false), T)...)) do binds
        for t in 1:T
            M[i[t], :] .= 0
            M[i[t], binds[t] ? i[t] : ζ[t]] = 1
        end
        u = M \ c
        (; i = u[i], x = u[x], π = u[π], ξ = u[ξ], ζ = u[ζ])
    end |> vec
end

"""
    later_rate_tradeoff(m, r, i₃) -> (; benefit, cost)

The marginal benefit and the marginal cost of a lower interest rate in period 3 when the interest
rate is zero in periods 1 and 2. The benefit is the fall in the loss of period 1, and the cost is
the rise in the losses of periods 2 and 3, per unit of i₃.
"""
function later_rate_tradeoff(m::DiscountingModel, r, i₃)
    (; x, π) = paths(m, [0, 0, i₃], r)
    marginal_loss(t) = begin                 # derivative of period t's loss as i₃ falls
        effect = response(m, 3 - t; cut = 1)
        m.β^(t - 1) * (m.ϑ * x[t] * effect.x + π[t] * effect.π)
    end
    return (; benefit = -marginal_loss(1), cost = marginal_loss(2) + marginal_loss(3))
end

"""
    later_rate(m, r) -> i₃

The rate in period 3 at which marginal benefit and marginal cost are equal, in closed form. It is
the optimal rate under commitment if the bound binds in periods 1 and 2 and the result is not negative.
"""
function later_rate(m::DiscountingModel, r)
    without_promise = paths(m, [0, 0, r[3]], r)
    effects = [response(m, 3 - t; cut = 1) for t in 1:3]
    product(t, z) = m.β^(t - 1) * (m.ϑ * effects[t].x * z.x[t] + effects[t].π * z.π[t])
    promise = (; x = [e.x for e in effects], π = [e.π for e in effects])
    return r[3] + sum(product(t, without_promise) for t in 1:3) / sum(product(t, promise) for t in 1:3)
end
