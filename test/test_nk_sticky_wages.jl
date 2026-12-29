# The New Keynesian model with sticky prices and wages: the numbers that the chapter prints, the
# claims it makes about the impulse responses, and closed-form solutions.

module TestStickyWages

using Test, BookCode, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "nk_sticky_wages", "welfare.jl"))

const BASELINE, ONLY_PRICES, ONLY_WAGES = last.(REGIMES)

@testset "Printed numbers: slopes, weights and welfare losses" begin
    (; λp, λw, κ) = phillips_curve_slopes(BASELINE)
    @test round(λp; digits = 4) == 0.0858
    @test round(λw; digits = 4) == 0.0078
    @test loss_weights(BASELINE).πw ≈ 11
    @test κ / λw ≈ 22                                       # the weight in Sims (2017)

    policies = [taylor_rule, price_inflation_targeting, wage_inflation_targeting, gap_targeting]
    loss(policy) = 1e5 * period_loss(BASELINE, policy(BASELINE, 0.01))
    @test round.(loss.(policies); digits = 2) == [2.64, 444.62, 0.52, 0.47]

    # The three targeting rules with the weight and the shock behind the table of Sims (2017).
    function sims_loss(policy)
        var = policy(BASELINE, 0.1)
        return κ / BASELINE.ϵp * var.y_gap + var.π + κ / λw * var.πw
    end
    @test round.(sims_loss.(policies[2:4]); digits = 4) == [1.0021, 0.0010, 0.0010]
end

@testset "Statements about the impulse responses" begin
    impact(p, shock) = map(first, responses(p, shock, 1.0))
    both, prices, wages = (impact(p, :a) for p in (BASELINE, ONLY_PRICES, ONLY_WAGES))
    @test both.y > 0 && both.n < 0 && both.i < 0 && both.r > 0 && both.w > 0
    @test prices.y < both.y < wages.y && prices.n < both.n < wages.n
    @test prices.y < 1 < wages.y                # output rises by 1 without rigidities
    @test both.μp > 0 && both.μw < 0

    both = impact(BASELINE, :z)
    @test both.i > 0 && both.r > 0
    @test all(<(0), (both.y, both.n, both.π, both.w))
    @test both.μp > 0 && both.μw > 0

    for shock in (:a, :z)
        @test all(abs.(responses(ONLY_WAGES, shock, 1.0).μp) .< 1e-12)
        @test all(abs.(responses(ONLY_PRICES, shock, 1.0).μw) .< 1e-12)
    end
end

@testset "Flexible prices or wages are the limit of little rigidity" begin
    # The difference is proportional to the Calvo parameter: at most 1e-4 when it is 1e-6.
    for shock in (:a, :z), (flexible, almost) in
            [ONLY_PRICES => StickyWageParameters(ϕw = 1e-6),
             ONLY_WAGES => StickyWageParameters(ϕp = 1e-6)]
        exact, close = responses(flexible, shock, 1.0), responses(almost, shock, 1.0)
        @test all(isapprox(exact[name], close[name]; atol = 1e-3) for name in keys(exact))
    end
end

@testset "Only prices sticky: the three-equation model" begin
    # Without wage rigidity marginal cost is (σ+φ) times the output gap, so the responses solve
    # the Phillips curve and the IS equation in the output gap alone. The natural real rate is
    # -σ(1-ρa)(1+φ)/(σ+φ)a, and without later shocks expected values are next period's values.
    p = StickyWageParameters(ϕw = 0, σ = 2, φ = 3)
    (; β, σ, φ, ρi, ϕπ, ρa) = p
    κ = phillips_curve_slopes(StickyWageParameters(σ = 2, φ = 3)).κ
    for shock in (:a, :z)
        (; y_gap, π, i, a) = responses(p, shock, 1.0)
        natural_rate = -σ * (1 - ρa) * (1 + φ) / (σ + φ) * a
        now, next = 1:20, 2:21
        @test π[now] ≈ β * π[next] + κ * y_gap[now]
        @test y_gap[now] ≈ y_gap[next] - (i[now] - π[next] - natural_rate[now]) / σ
        @test i[next] ≈ ρi * i[now] + (1 - ρi) * ϕπ * π[next]
    end
end

@testset "Targeting rules: closed form for the real wage" begin
    # Under the three targets wₜ - wₜ₋₁ = βEₜ(wₜ₊₁ - wₜ) - s(wₜ - aₜ), with s = λp if wage
    # inflation is zero and s = λp + λw if the output gap is zero. The solution is
    # wₜ = δwₜ₋₁ + h aₜ, where δ is the stable root of βδ² - (1+β+s)δ + 1 = 0.
    p = StickyWageParameters(σ = 2, φ = 3)
    (; β, σ, φ, ρa) = p
    (; λp, λw) = phillips_curve_slopes(p)
    function real_wage(s, periods)
        δ = (1 + β + s - sqrt((1 + β + s)^2 - 4β)) / 2β
        h = s / (1 + β + s - β * δ - β * ρa)
        w = zeros(periods + 1)                  # the first element is the period before the shock
        for t in 1:periods
            w[t+1] = δ * w[t] + h * ρa^(t - 1)
        end
        return w
    end

    w, a = real_wage(λp, 3000), ρa .^ (0:2999)
    var = wage_inflation_targeting(p, 1.0)
    @test var.π ≈ sum(abs2, diff(w)) rtol = 1e-8
    @test var.y_gap ≈ sum(abs2, (w[2:end] - a) / (σ + φ)) rtol = 1e-8
    @test abs(var.πw) < 1e-12

    # Discounted sums of the gaps to come give the two inflation rates.
    w = real_wage(λp + λw, 3000)
    gap_sum = zeros(3001)
    for t in 3000:-1:1
        gap_sum[t] = w[t+1] - a[t] + β * gap_sum[t+1]
    end
    var = gap_targeting(p, 1.0)
    @test var.π ≈ λp^2 * sum(abs2, gap_sum) rtol = 1e-8
    @test var.πw ≈ λw^2 * sum(abs2, gap_sum) rtol = 1e-8
end

end
