# The financial accelerator model of Bernanke, Gertler and Gilchrist (1999): the calibration and
# the impact responses that the chapter prints, what it says about the impulse responses, and the
# equations of the chapter.

module TestAccelerator

using Test

include(joinpath(@__DIR__, "..", "models", "bgg_accelerator", "model.jl"))

const WITH = AcceleratorParameters()
const WITHOUT = AcceleratorParameters(υ = 0)

@testset "BGG: calibration" begin
    p = WITH
    @test p.C_Y + p.I_Y + p.G_Y + p.Ce_Y ≈ 1
    @test 1 - p.α - p.labour_share ≈ 0.01                   # the labour share of entrepreneurs
    @test p.ζ / (1 - p.ρ) ≈ 1.1                             # long-run response to inflation
    # ϵ = (1-δ)/(RR+1-δ), where RR+1-δ is the return on capital: 2 percent a year above 1/β.
    @test round((1 - p.δ) / (1.02^0.25 / p.β); digits = 2) == p.ϵ
end

@testset "BGG: impact responses" begin
    impact(p, shock) = map(first, responses(p, shock))
    rounded(p, shock) = round.((impact(p, shock).Y, impact(p, shock).I); digits = 2)
    @test 4 * impact(WITH, :monetary_policy).rn ≈ -0.25     # 25 basis points a year
    @test 4 * impact(WITHOUT, :monetary_policy).rn ≈ -0.25
    @test rounded(WITH, :monetary_policy) == (1.29, 4.73)
    @test rounded(WITHOUT, :monetary_policy) == (0.60, 1.70)
    @test rounded(WITH, :productivity) == (2.06, 5.85)
    @test rounded(WITHOUT, :productivity) == (1.26, 2.35)
end

@testset "BGG: amplification and dampening" begin
    for shock in (:monetary_policy, :productivity, :government_spending, :net_worth)
        with, without = responses(WITH, shock), responses(WITHOUT, shock)
        @test with.Y[1] > without.Y[1] > 0 && with.I[1] > without.I[1] > 0
        @test all(<(0), with.premium) && all(iszero, without.premium)
    end

    # With ρa = 0.95 the accelerator dampens the responses and the premium rises.
    with = responses(AcceleratorParameters(ρa = 0.95), :productivity)
    without = responses(AcceleratorParameters(ρa = 0.95, υ = 0), :productivity)
    @test all(with.Y .< without.Y) && all(with.I .< without.I)
    @test all(>(0), with.premium)
end

@testset "BGG: the responses satisfy the equations of the chapter" begin
    # Without later shocks, expected values are next period's values.
    now, next = 1:20, 2:21
    for υ in (0.2, 0.0), ρa in (1.0, 0.95), shock in keys(SHOCKS)
        p = AcceleratorParameters(; υ, ρa)
        κ = phillips_slope(p)
        (; Y, C, I, G, Ce, r, N, rk, Q, X, K, H, π, rn, A, premium) =
            responses(p, shock; periods = 20)
        @test Y ≈ p.C_Y * C + p.I_Y * I + p.G_Y * G + p.Ce_Y * Ce
        @test C[now] ≈ C[next] - r[now]
        @test Ce ≈ N
        @test rk[next] - r[now] ≈ -p.υ * (N[now] - Q[now] - K[next]) atol = 1e-10
        @test rk[next] - r[now] ≈ premium[now] atol = 1e-10
        @test rk[next] ≈ (1 - p.ϵ) * (Y - K - X)[next] + p.ϵ * Q[next] - Q[now]
        @test Q ≈ p.φ * (I - K)
        @test Y ≈ A + p.α * K + p.labour_share * H
        @test Y - H - X - C ≈ H / p.η
        @test π[now] ≈ -κ * X[now] + p.β * π[next]
        @test K[next] ≈ p.δ * I[now] + (1 - p.δ) * K[now]
        @test N[next] ≈ p.γ / p.β * p.K_N * (rk[next] - r[now]) + r[now] + N[now]
        @test rn[next] ≈ p.ρ * rn[now] + p.ζ * π[now] atol = 1e-10
        @test rn[now] ≈ r[now] + π[next] atol = 1e-10
        @test A[next] ≈ p.ρa * A[now]
        @test G[next] ≈ p.ρg * G[now]

        # In period 0 nothing is inherited but the shock.
        net_worth_shock = shock == :net_worth ? SHOCKS.net_worth.size : 0.0
        @test K[1] == 0
        @test rk[1] ≈ (1 - p.ϵ) * (Y - X)[1] + p.ϵ * Q[1]
        @test N[1] ≈ p.γ / p.β * p.K_N * rk[1] + net_worth_shock
    end
end

end
