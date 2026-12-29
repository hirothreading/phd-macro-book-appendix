# Optimal monetary policy when the interest rate cannot fall below zero and the path of the natural
# real rate is known (perfect foresight), under discretion and under commitment.
#
# The model, with the efficient real rate rₜ equal to ρ = -log(β) after a finite number of periods:
#
#     xₜ = (1-α₁)xₜ₊₁ - (iₜ - πₜ₊₁ - rₜ)/σ,  πₜ = β(1-α₂)πₜ₊₁ + κxₜ,  iₜ ≥ 0.
#
# The central bank minimises ½Σβᵗ(πₜ² + ϑxₜ²). With the interest rate substituted out, the bound is
#
#     xₜ ≤ (1-α₁)xₜ₊₁ + (πₜ₊₁ + rₜ)/σ.
#
# The Lagrangian maximises minus the loss, with multipliers ξₜ on the Phillips curve and ζₜ ≥ 0 on
# the bound. Under commitment the first-order conditions are
#
#     πₜ = ξₜ - (1-α₂)ξₜ₋₁ + ζₜ₋₁/(βσ),
#     ϑxₜ = -κξₜ - ζₜ + (1-α₁)ζₜ₋₁/β,
#     ζₜ ≥ 0, iₜ ≥ 0, ζₜiₜ = 0.
#
# In all vectors the first element is period 0. Rates and inflation are per quarter, not in percent.

using LinearAlgebra

# For the slope of the Phillips curve and the weight, unless another model has included it already
isdefined(@__MODULE__, :OptimalPolicyParameters) || include("../nk_optimal_policy/model.jl")

"""
Parameters. The defaults of κ and ϑ are those of the chapter on optimal policy. They stay the same
when σ is changed here.
"""
@kwdef struct PerfectForesightModel
    β::Float64 = 0.99     # discount factor
    σ::Float64 = 1.0      # coefficient of relative risk aversion
    κ::Float64 = slope_and_weight(OptimalPolicyParameters()).κ
    ϑ::Float64 = slope_and_weight(OptimalPolicyParameters()).ϑ    # weight of the output gap in the loss
    α₁::Float64 = 0.0     # discounting of the expected output gap in the dynamic IS equation
    α₂::Float64 = 0.0     # extra discounting of expected inflation in the Phillips curve
end

"The interest rate from the dynamic IS equation, given r today and x and π today and tomorrow."
implied_rate(m, r, x, x_next, π_next) = r + π_next + m.σ * ((1 - m.α₁) * x_next - x)

"""
    known_fall(; r_L, t_Z) -> Vector

The efficient real rate in Galí's experiment: `r_L` in periods 0 to `t_Z`. It is ρ afterwards, which
the functions below assume for all periods after the end of the path.
"""
known_fall(; r_L = -0.01, t_Z = 5) = fill(r_L, t_Z + 1)

"The path `r` continued with ρ up to period `T`."
extend_rate(m, r, T) = [t <= length(r) ? float(r[t]) : -log(m.β) for t in 1:T+1]

# 1. The equilibrium at the bound, Yₜ = A Yₜ₊₁ + B rₜ with Y = (x, π)

"The matrices A and B of the two equations of the private sector when i = 0."
function bound_matrices(m)
    (; β, σ, κ, α₁, α₂) = m
    A = [1-α₁ 1/σ; κ*(1-α₁) β*(1-α₂)+κ/σ]
    B = [1/σ, κ/σ]
    return (; A, B)
end

# 2. Discretion

"""
    discretion_path(m, r; periods = length(r)) -> (; x, π, i, ζ, binding, r)

Optimal policy under discretion for the path `r`, followed by ρ for ever. The central bank takes the
future as given and there is no state variable, so the path is found backwards from x = π = 0, the
outcome once r = ρ for good. In each period the central bank would like to set
x = -κβ(1-α₂)πₜ₊₁/(ϑ+κ²). If this needs a negative interest rate, the rate is zero.
"""
function discretion_path(m, r; periods = length(r))
    (; β, σ, κ, ϑ, α₁, α₂) = m
    T = max(periods, length(r)) - 1
    r = extend_rate(m, r, T)
    x, π, i, ζ = (zeros(T + 1) for _ in 1:4)
    x_next = π_next = 0.0
    for t in T+1:-1:1
        unconstrained = -κ * β * (1 - α₂) * π_next / (ϑ + κ^2)
        highest = (1 - α₁) * x_next + (π_next + r[t]) / σ      # the output gap at i = 0
        x[t] = min(unconstrained, highest)
        π[t] = β * (1 - α₂) * π_next + κ * x[t]
        i[t] = unconstrained < highest ? implied_rate(m, r[t], x[t], x_next, π_next) : 0.0
        ζ[t] = unconstrained < highest ? 0.0 : -(ϑ * x[t] + κ * π[t])
        x_next, π_next = x[t], π[t]
    end
    return (; x, π, i, ζ, binding = ζ .> 0, r)
end

# 3. Commitment

"""
The stable root δ of the multiplier ξ once the bound no longer binds, ξₜ = δξₜ₋₁. With α₂ = 0, ξₜ is
the price level relative to its target and δ is the root of the chapter on optimal policy.
"""
function stable_root(m)
    (; β, κ, ϑ, α₂) = m
    a = 1 - α₂
    b = 1 + β * a^2 + κ^2 / ϑ
    return 2a / (b + sqrt(b^2 - 4β * a^2))
end

"""
    path_given_binding(m, r, binding; ξ_prev = 0, ζ_prev = 0) -> (; x, π, i, ξ, ζ, binding, r)

The path that satisfies the first-order conditions and the equations of the model if the bound binds
in the periods in which `binding` is true and in no other. `binding` covers periods 0 to T. It must
be false in period T, and r = ρ from T on. The path is an affine function of the multipliers of the
period before, `ξ_prev` and `ζ_prev`. Whether ζ ≥ 0 and i ≥ 0 hold is not checked here.
"""
function path_given_binding(m, r, binding; ξ_prev = 0.0, ζ_prev = 0.0)
    (; β, σ, κ, ϑ, α₁, α₂) = m
    T = length(binding) - 1
    T >= length(r) && !binding[end] ||
        error("The bound must be slack in the last period, which must come after the end of r.")
    r = extend_rate(m, r, T)
    δ = stable_root(m)

    # Four equations and the unknowns x, π, ξ, ζ for each period, stacked
    M, b = zeros(4(T + 1), 4(T + 1)), zeros(4(T + 1))
    for t in 0:T
        x, π, ξ, ζ = 4t .+ (1:4)
        nkpc, bound, foc_π, foc_x = 4t .+ (1:4)
        M[nkpc, π], M[nkpc, x] = 1, -κ
        if t < T
            M[nkpc, π+4] = -β * (1 - α₂)
        else                                    # πₜ₊₁ = (δ-(1-α₂))ξₜ after the last period
            M[nkpc, ξ] = -β * (1 - α₂) * (δ - (1 - α₂))
        end
        if binding[t+1]                         # i = 0
            M[bound, x], M[bound, x+4], M[bound, π+4] = 1, -(1 - α₁), -1 / σ
            b[bound] = r[t+1] / σ
        else
            M[bound, ζ] = 1
        end
        M[foc_π, π], M[foc_π, ξ] = 1, -1
        M[foc_x, x], M[foc_x, ξ], M[foc_x, ζ] = ϑ, κ, 1
        if t > 0
            M[foc_π, ξ-4], M[foc_π, ζ-4] = 1 - α₂, -1 / (β * σ)
            M[foc_x, ζ-4] = -(1 - α₁) / β
        else
            b[foc_π] = -(1 - α₂) * ξ_prev + ζ_prev / (β * σ)
            b[foc_x] = (1 - α₁) * ζ_prev / β
        end
    end
    x, π, ξ, ζ = collect.(eachrow(reshape(M \ b, 4, :)))
    ζ[.!binding] .= 0        # exactly, not up to rounding
    x_next, π_next = [x[2:end]; -κ / ϑ * δ * ξ[end]], [π[2:end]; (δ - (1 - α₂)) * ξ[end]]
    i = implied_rate.(Ref(m), r, x, x_next, π_next)
    i[binding] .= 0
    return (; x, π, i, ξ, ζ, binding = collect(binding), r)
end

"""
    commitment_path(m, r = Float64[]; ξ_prev = 0, ζ_prev = 0, periods = length(r) + 20)
        -> (; x, π, i, ξ, ζ, binding, r)

Optimal policy under commitment for the path `r`, followed by ρ for ever, given the multipliers of the
period before the path starts: zero for a plan that starts now, and the values that an earlier plan
has reached for its continuation.

The periods in which the bound binds may form any pattern. The search starts from no binding period,
solves, and switches the periods that violate ζ ≥ 0 or i ≥ 0. If switching all of them does not reduce
their number in a few attempts, it switches only the last of them until it does, which cannot cycle.
Among paths whose multipliers do not explode, the one that passes is the only one, because the loss is
strictly convex and the constraints are linear. The path covers at least `periods` periods and becomes longer until the bound is slack in its
last period. The bound is then slack for ever, because ξ decays at a constant rate.
"""
function commitment_path(m, r = Float64[]; ξ_prev = 0.0, ζ_prev = 0.0, periods = length(r) + 20)
    T = max(periods, length(r) + 1) - 1
    while T < 2000
        path = search_binding(m, r, T; ξ_prev, ζ_prev)
        path.i[end] >= 0 && return path
        T *= 2
    end
    error("The bound still binds after $T periods.")
end

function search_binding(m, r, T; ξ_prev, ζ_prev, tolerance = 1e-13, attempts = 5)
    binding = falses(T + 1)
    fewest, attempts_left = T + 2, attempts
    for _ in 1:10_000
        path = path_given_binding(m, r, binding; ξ_prev, ζ_prev)
        # The rate in period T is not forced to zero: a violation there means that T is too small.
        violated = [t <= T && (binding[t] ? path.ζ[t] < -tolerance : path.i[t] < -tolerance) for t in 1:T+1]
        any(violated) || return path
        if count(violated) < fewest
            fewest, attempts_left = count(violated), attempts
        else
            attempts_left -= 1
        end
        switched = attempts_left > 0 ? findall(violated) : [findlast(violated)]
        binding[switched] .= .!binding[switched]
    end
    error("No path satisfies the conditions for optimal policy with $T periods.")
end

# 4. The same solution as in Galí (2015): guess the last period t_C at the bound, with matrices

"""
    multiplier_matrices(m) -> (; M, H, J)

While the bound binds, (ξₜ, ζₜ) = H(ξₜ₋₁, ζₜ₋₁) - J(xₜ, πₜ). In the first period after it, and with
(ξ, ζ) from the last period at the bound, (x, π) = M(ξ, ζ).
"""
function multiplier_matrices(m)
    (; β, σ, κ, ϑ, α₁, α₂) = m
    a₁, a₂ = 1 - α₁, 1 - α₂
    ω = β * a₂ * (a₂ - stable_root(m))
    M = [-κ 1+ω; ω+κ^2/ϑ -κ/ϑ] \ [-ω*a₂ ω/(β*σ); 0 ω*a₁/(β*ϑ)]
    H = [a₂ -1/(β*σ); -κ*a₂ (a₁+κ/σ)/β]
    J = [0 -1; ϑ κ]
    return (; M, H, J)
end

"""
    exit_date_path(m, r, t_C; ξ_prev = 0, ζ_prev = 0) -> (; x, π, i, ξ, ζ)

The path for periods 0 to `t_C`+1 if the bound binds from period 0 to `t_C` and never again. `t_C` must
not be before the last period of `r`. It is the solution if ζ ≥ 0 up to `t_C` and i ≥ 0 in `t_C`+1.
"""
function exit_date_path(m, r, t_C; ξ_prev = 0.0, ζ_prev = 0.0)
    t_C >= length(r) - 1 || error("t_C must not be before the last period of r.")
    (; A, B) = bound_matrices(m)
    (; M, H, J) = multiplier_matrices(m)
    r = extend_rate(m, r, t_C + 1)
    n = 4(t_C + 2)
    Y(t) = 4t .+ (1:2)       # positions of (xₜ, πₜ)
    Z(t) = 4t .+ (3:4)       # positions of (ξₜ, ζₜ)
    S, b = Matrix(1.0I, n, n), zeros(n)
    for t in 0:t_C
        S[Y(t), Y(t + 1)] = -A
        b[Y(t)] = B * r[t+1]
    end
    S[Y(t_C + 1), Z(t_C)] = -M
    for t in 0:t_C+1
        S[Z(t), Y(t)] = J
        t > 0 ? S[Z(t), Z(t - 1)] = -H : b[Z(t)] = H * [ξ_prev, ζ_prev]
    end
    x, π, ξ, ζ = collect.(eachrow(reshape(S \ b, 4, :)))
    δ = stable_root(m)
    x_next, π_next = [x[2:end]; -m.κ / m.ϑ * δ * ξ[end]], [π[2:end]; (δ - (1 - m.α₂)) * ξ[end]]
    return (; x, π, i = implied_rate.(Ref(m), r, x, x_next, π_next), ξ, ζ)
end

"""
    exit_date_check(m, r, t_C) -> (; smallest_ζ, next_rate)

The two numbers that decide whether `t_C` is the last period at the bound: the smallest multiplier ζ up
to `t_C` and the interest rate in `t_C`+1. The guess is too short if the rate is negative, and too long
if the multiplier is.
"""
function exit_date_check(m, r, t_C)
    path = exit_date_path(m, r, t_C)
    return (; smallest_ζ = minimum(path.ζ[1:t_C+1]), next_rate = path.i[t_C+2])
end

# 5. The price level

"The log price level relative to the period before the path starts: the sum of inflation so far."
price_level(path) = cumsum(path.π)

"""
    price_level_target(m, path) -> Float64

The log price level, relative to the period before the path starts, to which the economy returns under
commitment if α₂ = 0 and the initial multipliers are zero. Every period at the bound raises it.
"""
price_level_target(m, path) = sum(path.ζ) / (m.β * m.σ)

# 6. The loss

"""
    loss(m, path) -> Float64

The loss ½Σβᵗ(πₜ² + ϑxₜ²) over all periods. After the last period of a commitment path x and π shrink
by the factor δ in every period; after a path under discretion they are zero.
"""
function loss(m, path)
    (; β, κ, ϑ, α₂) = m
    period_loss(x, π) = (π^2 + ϑ * x^2) / 2
    T = length(path.x) - 1
    total = sum(β^t * period_loss(path.x[t+1], path.π[t+1]) for t in 0:T)
    haskey(path, :ξ) || return total
    δ = stable_root(m)
    first_after = period_loss(-κ / ϑ * δ * path.ξ[end], (δ - (1 - α₂)) * path.ξ[end])
    return total + β^(T + 1) * first_after / (1 - β * δ^2)
end
