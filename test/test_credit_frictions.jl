# The models of Kiyotaki and Moore (1997) and Iacoviello (2005): the numbers that the chapter
# prints, closed forms, and the chapter's equations before any substitution.

module TestKiyotakiMoore

using Test, BookCode

include(joinpath(@__DIR__, "..", "models", "kiyotaki_moore", "model.jl"))

const P = KiyotakiMooreParameters()

@testset "Kiyotaki-Moore: steady state and assumptions" begin
    (; β, β′, m, K, a, c) = P
    s = steady_state(P)
    @test round(s.k; digits = 2) == 0.84
    @test round(efficient_land(P); digits = 2) == 0.91
    @test s.φ ≈ 20 && s.μ ≈ (β′ - β) * β * c / (a * (1 - β)) ≈ 0.21

    # The equilibrium conditions of the chapter in the steady state.
    @test s.x + m * s.x′ ≈ s.Y
    @test s.b / β′ + s.x ≈ (a + c) * s.k + s.b
    @test s.q ≈ β′ * (marginal_product(s.k′, P) + s.q)
    @test s.q * (1 + s.φ) + β * c * s.φ ≈ β * (1 + s.φ) * (a + c + s.q) + s.μ * s.q

    # Condition (5) and Assumption 2 of the paper.
    @test marginal_product(0, P) > a / β′ > marginal_product(K / m, P)
    @test β * c > (1 - β) * a
end

@testset "Kiyotaki-Moore: closed form of the paper" begin
    # The two equations after (14a) and (14b) in the paper, where 1/η is the elasticity of the
    # user cost of land with respect to the farmers' land.
    (; k, k′) = steady_state(P)
    inverse_η = -P.β′ * marginal_product_slope(k′, P) / P.m * k / P.a
    R = 1 / P.β′
    irf = responses(P, 0.01)                    # a shock of one percent
    @test irf.q[1] ≈ inverse_η
    @test irf.k[1] ≈ (1 + R / (R - 1) * inverse_η) / (1 + inverse_η)
    @test irf.k[2:end] ≈ irf.k[1:end-1] / (1 + inverse_η)
end

"""
The perfect foresight path of farmers' land without linearisation. From period 1 on, farmers
spend their tradable output on the user cost of land, u(k)k = a k₋₁. In period 0 the gain on
the land that they hold comes on top. Both equations are solved by bisection.
"""
function exact_land(shock; periods = 60)
    (; β′, m, K, a, z) = P
    steady = steady_state(P)
    u(k) = β′ * marginal_product((K - k) / m, P)
    function bisect(f, low, high)
        for _ in 1:200
            middle = (low + high) / 2
            f(middle) > 0 ? (high = middle) : (low = middle)
        end
        return (low + high) / 2
    end
    function path(k0)
        land = [k0]
        for _ in 1:periods
            push!(land, bisect(k -> u(k) * k - a * land[end], 0.0, K))
        end
        return land
    end
    price_gain(land) = sum(β′^(t - 1) * (u(k) - a) for (t, k) in enumerate(land))
    # At the steady state the excess below falls with k0, so the bisection uses minus it.
    excess(k0) = a * steady.k * (1 + shock) + steady.k * price_gain(path(k0)) - u(k0) * k0
    return path(bisect(k0 -> -excess(k0), steady.k, steady.k * 1.01))
end

@testset "Kiyotaki-Moore: the linear solution and the size of the shock" begin
    k = steady_state(P).k
    linear(shock) = responses(P, shock).k[1]
    exact(shock) = 100 * (exact_land(shock)[1] / k - 1)
    @test linear(1e-8) ≈ exact(1e-8) rtol = 1e-3
    @test 1.02 < linear(PRODUCTIVITY_SHOCK) / exact(PRODUCTIVITY_SHOCK) < 1.03
    @test 1.3 < linear(2e-5) / exact(2e-5) < 1.4

    # The multipliers stay positive with the shock of the figure. μ reaches zero at 0.0037 percent.
    irf = responses(P, PRODUCTIVITY_SHOCK)
    @test all(>(-100), irf.μ) && all(>(-100), irf.φ)
    @test 3.7e-5 < PRODUCTIVITY_SHOCK * 100 / -irf.μ[1] < 3.8e-5
end

@testset "Kiyotaki-Moore: statements about the impulse responses" begin
    irf = responses(P, PRODUCTIVITY_SHOCK)
    @test irf.Y[1] ≈ 100 * PRODUCTIVITY_SHOCK
    @test argmax(irf.Y) == 2 && 16 < irf.Y[2] / irf.Y[1] < 17
    @test all(>(0), irf.k) && all(>(0), irf.q) && all(<(0), irf.k′) && all(<(0), irf.μ)
end

end

module TestIacovielloBasic

using Test, BookCode

include(joinpath(@__DIR__, "..", "models", "iacoviello_basic", "model.jl"))

const P = IacovielloParameters()

@testset "Iacoviello, basic model: steady state" begin
    (; β, γ, υ, m, X) = P
    (; qh_Y, b_Y, c_Y, h_H) = steady_state(P)
    @test 1 ≈ γ * (υ / (qh_Y * X) + 1) + m * (β - γ)            # housing, entrepreneurs
    @test b_Y ≈ c_Y + b_Y / β + (1 - υ) / X - 1 / X             # budget, entrepreneurs
    @test round(h_H; digits = 2) == 0.20                        # section II.F of the paper
end

@testset "Iacoviello, basic model: the 14 log-linear equations of the chapter" begin
    p = IacovielloParameters(r_Y = 0.13)        # so that every coefficient is tested
    (; β, γ, υ, j, m, η, θ, X, r_R, r_π, r_Y) = p
    (; qh_Y, b_Y, c_Y, c′_Y, h_H) = steady_state(p)
    irf = responses(p, 1.0)
    now, next = 1:40, 2:41
    lag(path) = [0; path[1:39]]                 # everything is at the steady state before
    (; c′, c, q, π, R, Y, X̂, h, b, rr, λ) = (; irf..., X̂ = irf.X)
    λc = β - γ

    # The three variables that the reduced system leaves out.
    h′ = -h_H / (1 - h_H) * h
    L = (Y[now] - υ * lag(h)) / (1 - υ)
    w = (η - 1) * L + c′[now]

    jc_qh = 1 - β                               # j c̄′/(q̄h̄′)
    @test jc_qh ≈ j * c′_Y / (qh_Y * (1 - h_H) / h_H)
    @test q[now] ≈ jc_qh * (c′ - h′)[now] + β * (c′[now] - c′[next] + q[next])
    @test c′[now] ≈ c′[next] - rr[now]
    @test υ * lag(h) - υ * L ≈ w + X̂[now]
    share = υ / (qh_Y * X)
    @test q[now] ≈ γ * (c[now] - c[next]) * (share + 1) + γ * share * (Y[next] - X̂[next] - h[now]) +
                   γ * q[next] + m * λc * (λ[now] + c[now] + q[next] + π[next])
    @test -c[now] ≈ -γ / β * c[next] + γ / β * rr[now] + λc / β * (λ + R)[now]
    @test b[now] ≈ q[next] + h[now] - rr[now]
    @test π[now] ≈ -(1 - θ) * (1 - θ * β) / θ * X̂[now] + β * π[next]
    @test R[next] ≈ r_R * R[now] + (1 - r_R) * ((1 + r_π) * π[now] + r_Y * Y[now])
    @test Y ≈ c_Y * c + c′_Y * c′
    @test c_Y * c[now] ≈ b_Y * b[now] - qh_Y * (h[now] - lag(h)) -
                         b_Y / β * (lag(R) + lag(b) - π[now]) - (1 - υ) / X * (w + L) +
                         (Y - X̂)[now] / X
    @test rr[now] ≈ R[now] - π[next]
end

@testset "Iacoviello, basic model: the policy shock" begin
    irf = responses(P, POLICY_SHOCK)
    @test all(<(0), first.((irf.Y, irf.π, irf.q, irf.b, irf.h, irf.c)))
    @test irf.q[2] < 0 && irf.λ[1] > 0
    @test round.(first.((irf.Y, irf.π, irf.q)); digits = 2) == (-0.98, -0.13, -1.12)
    @test round(irf.λ[1]) == 109
    # The paper reports a total output loss of 4.42 percent after 40 quarters.
    @test sum(irf.Y[1:40]) ≈ -4.39 atol = 0.005
    @test sum(responses(P, POLICY_SHOCK; periods = 400).Y) ≈ -4.42 atol = 0.005
end

end
