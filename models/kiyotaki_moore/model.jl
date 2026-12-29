# The simple credit cycles model of Kiyotaki and Moore (1997) as the book sets it out: steady
# state, efficient allocation, and first-order responses to a one-period productivity shock.
# Farmers' variables have no prime and gatherers' variables have one, as in the chapter.

using BookCode

"The calibration of the chapter. G(k′) = (z + k′)^α is the output of a gatherer."
Base.@kwdef struct KiyotakiMooreParameters
    β::Float64 = 0.98       # discount factor of farmers
    β′::Float64 = 0.99      # discount factor of gatherers
    m::Float64 = 0.5        # gatherers per farmer
    K::Float64 = 1.0        # supply of land
    a::Float64 = 0.7        # farmers' tradable output per unit of land
    c::Float64 = 0.3        # farmers' non-tradable output per unit of land
    z::Float64 = 0.01       # constant in the gatherers' technology
    α::Float64 = 1 / 3      # curvature of the gatherers' technology
end

"""
The productivity shock ϵ₀ of the figure, 0.0001 percent. It has to be tiny, because farmers owe
almost the whole value of their land. In the linear solution a shock of 0.0037 percent already
brings the multiplier μ to zero, where the borrowing constraint stops binding. With 0.0001
percent, the linear responses are within about 2 percent of the exact ones.
"""
const PRODUCTIVITY_SHOCK = 1e-6

gatherer_output(k′, p::KiyotakiMooreParameters) = (p.z + k′)^p.α
marginal_product(k′, p::KiyotakiMooreParameters) = p.α * (p.z + k′)^(p.α - 1)
marginal_product_slope(k′, p::KiyotakiMooreParameters) = p.α * (p.α - 1) * (p.z + k′)^(p.α - 2)

"Total output Y = (a + c)k + mG(k′) when farmers hold the land k."
total_output(k, p::KiyotakiMooreParameters) =
    (p.a + p.c) * k + p.m * gatherer_output((p.K - k) / p.m, p)

"The steady state in which the borrowing constraint and the consumption constraint bind."
function steady_state(p::KiyotakiMooreParameters)
    (; β, β′, m, K, a, c, z, α) = p
    q = a / (1 - β′)
    k′ = (β′ * α / a)^(1 / (1 - α)) - z
    k = K - m * k′
    b = β′ * q * k
    x = c * k
    x′ = a * k / m + gatherer_output(k′, p)
    φ = (a * (β - 1) + β * c) / (a * (1 - β))
    μ = (β′ - β) * (1 + φ)
    return (; x, x′, k, k′, b, q, μ, φ, Y = total_output(k, p))
end

"Farmers' land in the efficient allocation, where the marginal products of land are equal."
efficient_land(p::KiyotakiMooreParameters) =
    p.m * p.z + p.K - p.m * (p.α / (p.a + p.c))^(1 / (1 - p.α))

"""
    solve_kiyotaki_moore(p) -> LinearSolution

The linearised model A₀EₜWₜ₊₁ = D₀Wₜ for W = (q, φ, n, k), in deviations from the steady state.

The jump variables are the land price q and the multiplier φ on the consumption constraint.
The state n is what the farmers' budget would let them spend on land at the steady-state
price: tradable output and old land less the repayment of debt,

    nₜ = (a + q̄)kₜ₋₁ - bₜ₋₁/β′ + a k̄ ϵₜ.

The debt was fixed before the shock, so a rise in q adds k̄q to the farmers' net worth. Land k
is static. The user cost of land, uₜ = qₜ - β′qₜ₊₁ = β′G′(k′ₜ), rises with k at the rate u_k.
"""
function solve_kiyotaki_moore(p::KiyotakiMooreParameters)
    (; β, β′, m, a) = p
    (; k, k′, φ) = steady_state(p)
    u_k = -β′ * marginal_product_slope(k′, p) / m

    A0 = [β′  0    0  0             # price of land:        q = u + β′q₊₁
          0   a*β  0  0             # farmers' land choice: (1+φ)u = β(c + a(1+φ₊₁))
          k   0    1  0             # net worth next period: k̄q₊₁ + n₊₁ = a k, as b/β′ = q₊₁k
          0   0    0  0]            # demand for land:      u k = a k̄ + net worth
    D0 = [1   0    0  -u_k
          0   a    0  (1+φ)*u_k
          0   0    0  a
          k   0    1  -(a + k*u_k)]
    return solve_linear_re(A0, D0; n_jump = 2, n_state = 1)
end

"""
    responses(p, shock; periods = 12) -> NamedTuple

First-order responses, in percent of the steady state, to a productivity shock ϵ₀ = `shock`
that lasts for one period, period 0. Land k and k′ is the land chosen in the period.
"""
function responses(p::KiyotakiMooreParameters, shock::Real; periods::Integer = 12)
    (; β, β′, m, a, c) = p
    steady = steady_state(p)
    # One more period, because μ depends on φ in the next period.
    paths = impulse_responses(solve_kiyotaki_moore(p), [a * steady.k * shock]; periods = periods + 1)
    q, φ, _, k = eachcol(paths)

    # The borrowing constraint: 1 + φₜ = (β(1 + φₜ₊₁) + μₜ)/β′.
    μ = β′ * φ[1:end-1] - β * φ[2:end]
    # Output is produced with the land of the period before, and productivity is back at its
    # steady state after period 0.
    Y = [steady.Y * shock; (a + c - marginal_product(steady.k′, p)) * k[1:end-2]]

    percent(path, level) = 100 * path / level
    return (; k = percent(k[1:end-1], steady.k), k′ = percent(-k[1:end-1] / m, steady.k′),
            Y = percent(Y, steady.Y), q = percent(q[1:end-1], steady.q),
            μ = percent(μ, steady.μ), φ = percent(φ[1:end-1], steady.φ))
end
