# Forward guidance: the closed forms of the announcement against the recursion and against the
# equations of all periods solved at once; optimal policy in three periods against a direct
# minimisation of the loss; and the published results of Nakata, Ogaki, Schmidt and Yoo (2019), who
# write σ for our 1/σ, λ for ϑ, α for α₁ and y for x.

module TestForwardGuidance

using Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "forward_guidance", "model.jl"))

const DISCOUNTING = [(0, 0), (0.03, 0), (0.15, 0.2), (0.5, 0), (0, 0.5), (0.5, 0.5), (0.8, 0.8), (0.4, 1), (1, 1)]
const PRIVATE_SECTOR = [(;), (; σ = 2.0), (; σ = 0.5), (; σ = 2.0, κ = 0.02, ϑ = 0.02 / 9),
                        (; β = 0.97, σ = 0.4, κ = 0.05, ϑ = 0.1)]
const MODELS = [DiscountingModel(; p..., α₁, α₂) for p in PRIVATE_SECTOR for (α₁, α₂) in DISCOUNTING]

"The output gap and inflation from the equations of all periods as one linear system."
function stacked(m, i, r)
    T = length(i)
    lead = diagm(1 => ones(T - 1))
    M = [(I-(1-m.α₁)*lead) (-lead/m.σ); (-m.κ*Matrix(I, T, T)) (I-m.β*(1-m.α₂)*lead)]
    z = M \ [(r - i) / m.σ; zeros(T)]
    return (; x = z[1:T], π = z[T+1:end])
end

@testset "Forward guidance" begin

@testset "Announcement: recursion, closed form, stacked system" begin
    for m in MODELS, k in (1, 2, 5, 10)
        s = announced_cut(m, k; cut = 0.0025, periods = k + 2)
        direct = stacked(m, s.i, fill(steady_state_rate(m), k + 2))
        @test s.x ≈ direct.x && s.π ≈ direct.π
        @test s.x[k+1:end] == s.π[k+1:end] == [0, 0]
        for t in 1:k
            closed = response(m, k - t; cut = 0.0025)
            @test s.x[t] ≈ closed.x && s.π[t] ≈ closed.π
        end
    end
end

@testset "Announcement: two periods by hand" begin
    for m in MODELS
        (; β, σ, κ, α₁, α₂) = m
        s = announced_cut(m, 2; cut = 0.0025)
        @test s.x ≈ 0.0025 / σ * [1 - α₁ + κ / σ, 1]
        @test s.π ≈ 0.0025 * κ / σ * [1 - α₁ + κ / σ + β * (1 - α₂), 1]
    end
end

@testset "Announcement: roots and growth with the horizon" begin
    for m in MODELS
        λ₁, λ₂ = roots(m)
        @test [λ₂, λ₁] ≈ eigvals(expectations_matrix(m)) atol = 1e-12
        @test effect_dies_out(m) == (λ₁ < 1)
        @test 0 <= λ₂ <= m.β * (1 - m.α₂) < λ₁
        effects = [response(m, j; cut = 1) for j in 0:40]
        dx, dπ = diff([e.x for e in effects]), diff([e.π for e in effects])
        if m.α₁ == m.α₂ == 0
            @test λ₂ < m.β && λ₁ > 1 + m.κ / m.σ
            @test all(>(0), dx) && all(>(0), dπ)
        elseif effect_dies_out(m)
            @test all(<(0), dx)                                  # falls from the first period on
            @test issorted(sign.(dπ); rev = true)                # may rise first, then falls
            @test response(m, 2000; cut = 1).x < 1e-3
        else
            @test dx[end] > 0 && dπ[end] > 0
        end
    end
    @test !effect_dies_out(DiscountingModel(α₁ = 0.15, α₂ = 0.20))
    @test effect_dies_out(DiscountingModel(α₁ = 0.5, α₂ = 0.5))
end

@testset "The table of published degrees of discounting" begin
    printed = [(0, 0) => (1.50, 1.10), (0.03, 0) => (1.49, 1.08), (0.0025, 0.083) => (1.45, 1.07), (0.15, 0.20) => (1.29, 0.92)]
    for ((α₁, α₂), (baseline, flatter)) in printed
        # The larger eigenvalue, computed from the matrix and not from the closed form
        eigenvalue(; p...) = maximum(eigvals(expectations_matrix(DiscountingModel(; α₁, α₂, p...))))
        @test eigenvalue() ≈ first(roots(DiscountingModel(; α₁, α₂)))
        @test eigenvalue() ≈ baseline atol = 0.005
        @test eigenvalue(; σ = 2.0, κ = 0.02) ≈ flatter atol = 0.005
    end
end

@testset "Announcement: a cut in the real rate instead" begin
    # With the real rate fixed before the cut, output does not grow with k and inflation is bounded.
    m = DiscountingModel()
    for k in (2, 10)
        inflation = 0.0
        for t in k:-1:1
            inflation = m.β * inflation + m.κ * 0.0025 / m.σ
        end
        @test inflation ≈ m.κ * 0.0025 / m.σ * (1 - m.β^k) / (1 - m.β)
        @test inflation <= announced_cut(m, k; cut = 0.0025).π[1]
    end
end

@testset "Announcement at a second calibration" begin
    initial_gap(α₁, α₂) = 100 * announced_cut(DiscountingModel(; κ = 0.2, α₁, α₂), 10; cut = 0.000466).x[1]
    @test initial_gap(0, 0) ≈ 1.50 atol = 0.005
    @test initial_gap(0.5, 0) ≈ 0.19 atol = 0.005
    @test initial_gap(0.5, 0.5) ≈ 0.016 atol = 0.0005
end

"The lowest loss on successively finer grids of the three interest rates."
function grid_minimum(m, r)
    # z is linear in i, so the loss at every grid point comes from the responses to unit rates.
    base = paths(m, zeros(3), r)
    units = [paths(m, Float64.(1:3 .== t), zeros(3)) for t in 1:3]
    objective(i) = loss(m, base.x + sum(i[t] * units[t].x for t in 1:3),
                        base.π + sum(i[t] * units[t].π for t in 1:3))
    best, step = [0.01, 0.01, 0.01], 0.01
    while step > 1e-7
        candidates = [max.(0, best + step * [a, b, c]) for a in -2:2, b in -2:2, c in -2:2]
        new = candidates[argmin(objective.(candidates))]
        new == best ? (step /= 2) : (best = new)
    end
    return best, objective(best)
end

@testset "Three periods: commitment against direct minimisation" begin
    for m in MODELS, r₁ in (-0.01, -0.04, -0.09)
        ρ = steady_state_rate(m)
        r = [r₁, ρ, ρ]
        s = commitment(m, r)
        @test all(>=(-1e-12), [s.i; s.ζ]) && all(<(1e-14), abs.(s.i .* s.ζ))
        path = paths(m, s.i, r)
        @test path.x ≈ s.x && path.π ≈ s.π
        i, lowest = grid_minimum(m, r)
        @test loss(m, s.x, s.π) <= lowest + 1e-16
        @test loss(m, s.x, s.π) ≈ lowest rtol = 1e-4
        # Only one combination of regimes passes (two coincide if a rate is exactly zero).
        valid = [c for c in commitment_candidates(m, r) if all(>=(-1e-12), [c.i; c.ζ])]
        @test all(c -> isapprox(c.i, s.i; atol = 1e-9), valid)
        # Commitment is at least as good as discretion, which discounting does not change.
        d = discretion(m, r)
        @test d.x ≈ [r₁ / m.σ, 0, 0] atol = 1e-15
        @test d.π ≈ m.κ * d.x atol = 1e-15
        @test loss(m, s.x, s.π) <= loss(m, d.x, d.π)
    end
end

@testset "Three periods: without a binding bound there is nothing to do" begin
    s = commitment(DiscountingModel(), [0.002, 0.01, 0.01])
    @test s.i ≈ [0.002, 0.01, 0.01] && norm([s.x; s.π; s.ξ; s.ζ]) < 1e-14
end

@testset "Three periods: the choice of the later rate" begin
    for m in MODELS
        ρ = steady_state_rate(m)
        r = [-0.04, ρ, ρ]
        i₃ = later_rate(m, r)
        tradeoff = later_rate_tradeoff(m, r, i₃)
        @test tradeoff.benefit ≈ tradeoff.cost atol = 1e-15
        s = commitment(m, r)
        s.i[2] < 1e-12 && s.i[3] > 1e-12 && @test s.i[3] ≈ i₃
        # The marginal benefit and cost against numerical derivatives.
        period_loss(t, i) = (p = paths(m, [0, 0, i], r); m.β^(t - 1) * (p.π[t]^2 + m.ϑ * p.x[t]^2) / 2)
        slope(t) = (period_loss(t, 0.005 - 1e-5) - period_loss(t, 0.005 + 1e-5)) / 2e-5
        tradeoff = later_rate_tradeoff(m, r, 0.005)
        @test tradeoff.benefit ≈ -slope(1) rtol = 1e-6
        @test tradeoff.cost ≈ slope(2) + slope(3) rtol = 1e-6
    end
end

@testset "Three periods: static Phillips curve in closed form" begin
    for p in PRIVATE_SECTOR
        later_gap(α₁) = begin
            m = DiscountingModel(; p..., α₁, α₂ = 1)
            ρ = steady_state_rate(m)
            Ω = 1 - α₁ + m.κ / m.σ
            u = Ω + m.β / Ω
            gap = (0.04 - ρ * u) / (m.σ * (u^2 - m.β))
            @test (ρ - later_rate(m, [-0.04, ρ, ρ])) / m.σ ≈ gap
            gap
        end
        m = DiscountingModel(; p...)
        largest, same = 1 - sqrt(m.β) + m.κ / m.σ, 1 + m.κ / m.σ - m.β / (1 + m.κ / m.σ)
        @test later_gap(largest) > max(later_gap(largest - 0.01), later_gap(largest + 0.01))
        @test later_gap(same) ≈ later_gap(0)
        @test later_gap(same / 2) > later_gap(0) > later_gap(min(1, same + 0.1))
    end
end

@testset "Nakata, Ogaki, Schmidt and Yoo (ECB Working Paper 2220)" begin
    # Rates in percent a year in period 3, read off their Figures 1 and B.1.
    r = [-0.03825, 0.0075, 0.0075]
    model(α₁; κ = 0.2, ϑ = 0.02) = DiscountingModel(; β = 0.9925, κ, ϑ, α₁)
    @test 400 * commitment(model(0), r).i ≈ [0, 0, 1.5] atol = 0.05
    @test 400 * commitment(model(0.5), r).i ≈ [0, 0, 0.8] atol = 0.05
    @test 100 * discretion(model(0), r).x[1] ≈ -3.8 atol = 0.05
    @test 400 * discretion(model(0), r).π[1] ≈ -3.1 atol = 0.05
    # For Figure B.1 the paper states κ = 0.02 only. The other two values are inferred: r₁ = -0.03 from the
    # recession of 3 percent under the simple rule in the figure, and ϑ = κ/10 from their Table 1.
    r = [-0.03, 0.0075, 0.0075]
    @test 400 * commitment(model(0; κ = 0.02, ϑ = 0.002), r).i ≈ [0, 0, 1.5] atol = 0.05
    @test 400 * commitment(model(0.5; κ = 0.02, ϑ = 0.002), r).i ≈ [0, 0, 1.75] atol = 0.05
end

end

end

# Discounting and the time at zero in the two-state model of an uncertain crisis: existence under
# discretion, the limits, and the infinite-horizon results of Nakata, Ogaki, Schmidt and Yoo (2019).

module TestDiscountingDuration

using Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "elb_two_state", "commitment.jl"))

const DISCOUNTING = [(0, 0), (0.05, 0), (0, 0.05), (0.1, 0.1), (0.5, 0.2), (0.2, 0.9), (1, 1)]
const PRIVATE_SECTOR = [(;), (; σ = 0.5), (; κ = 0.172), (; σ = 0.5, κ = 0.172, p = 0.8), (; σ = 1.0, κ = 0.1, β = 0.97, p = 0.6)]
const MODELS = [TwoStateModel(; p..., α₁, α₂) for p in PRIVATE_SECTOR for (α₁, α₂) in DISCOUNTING]
"The larger root of the system at the bound, which decides whether an announcement's effect dies out."
largest_root(m) = maximum(eigvals(bound_matrices(m).A))

@testset "Discounting in the two-state model" begin

@testset "Existence under discretion" begin
    for m in MODELS
        (; β, σ, κ, α₁, α₂, p, r_L) = m
        D = (1 - (1 - α₁) * p) * (1 - β * (1 - α₂) * p) - p * κ / σ
        @test D ≈ p * κ / σ * (slope_ratio(m) - 1)
        @test (D > 0) == (slope_ratio(m) > 1) == (p * largest_root(m) < 1)
        solutions = discretion_solutions(m)
        trap = filter(s -> s.regimes == "(ZIR, PIR)", solutions)
        @test length(trap) == (D > 0)
        if D > 0
            @test only(trap).x[1] ≈ (1 - β * (1 - α₂) * p) * r_L / (σ * D)
            @test only(trap).π[1] ≈ κ * r_L / (σ * D)
            @test only(trap).x[2] ≈ 0 atol = 1e-14
            # The permanent trap is there as well unless the larger root is below one.
            @test ("(ZIR, ZIR)" in [s.regimes for s in solutions]) == (largest_root(m) > 1)
        end
        α₁ < 1 && @test slope_ratio(m) < slope_ratio(TwoStateModel(; β, σ, κ, p, α₁ = (1 + α₁) / 2, α₂))
        α₂ < 1 && @test slope_ratio(m) < slope_ratio(TwoStateModel(; β, σ, κ, p, α₁, α₂ = (1 + α₂) / 2))
    end
    @test !all(m -> slope_ratio(m) > 1, MODELS) && any(m -> slope_ratio(m) > 1, MODELS)
end

@testset "Promises accumulate at the rate of the announcement's effect" begin
    for m in MODELS
        roots, promises = eigvals(bound_matrices(m).A), eigvals(multiplier_matrices(m).H)
        @test sort(real(promises)) ≈ sort(real(roots)) / m.β atol = 1e-10
    end
end

expected_quarters(α₁, α₂; changes...) = expected_extra_periods(commitment_plan(TwoStateModel(; α₁, α₂, changes...); final_date = 100))

@testset "The time at zero, same shock" begin
    grid = (0, 0.1, 0.3, 0.5)
    quarters = [expected_quarters(a, b) for a in grid, b in grid]
    @test quarters[1, 1] ≈ 3.47 atol = 0.005
    @test all(<=(quarters[1, 1] + 1e-12), quarters)
    @test quarters[4, 4] < quarters[4, 1] < quarters[1, 4] < quarters[1, 1]
    @test expected_quarters(0.2, 0.2) ≈ 2.87 atol = 0.005
    # With full discounting in both equations there is almost nothing to gain from commitment.
    m = TwoStateModel(; α₁ = 1, α₂ = 1)
    plan = commitment_plan(m; final_date = 100)
    @test all(==(0), extra_periods(plan))
    @test 0.99 < expected_loss(plan) / discretion(m).loss[1] < 1
end

@testset "The time at zero, same recession" begin
    x = discretion(TwoStateModel()).x[1]
    same_recession(a) = -0.005 * x / discretion(TwoStateModel(; α₁ = a, α₂ = a)).x[1]
    @test discretion(TwoStateModel(; α₁ = 0.1, α₂ = 0.1, r_L = same_recession(0.1))).x[1] ≈ x
    @test 400 * same_recession(0.1) ≈ -16.6 atol = 0.05
    with, without = [[expected_quarters(d * a, d * a; r_L = same_recession(a)) for a in (0.1, 0.2)] for d in (1, 0)]
    @test with ≈ [18.35, 15.64] atol = 0.005
    @test without ≈ [16.92, 22.07] atol = 0.005
end

@testset "A shock to the Phillips curve in the crisis" begin
    e = -0.001
    m = TwoStateModel(; α₁ = 0.1, α₂ = 0.2, p = 0.8)
    plan = commitment_plan(m; final_date = 60, cost_push = e)
    (; low, recovery) = plan
    for t in 1:59
        Ex, Eπ = m.p * low.x[t+1] + (1 - m.p) * recovery[t].x[1], m.p * low.π[t+1] + (1 - m.p) * recovery[t].π[1]
        @test low.π[t] ≈ m.β * (1 - m.α₂) * Eπ + m.κ * low.x[t] + e atol = 1e-13
        @test low.x[t] ≈ (1 - m.α₁) * Ex - (low.i[t] - Eπ - m.r_L) / m.σ atol = 1e-13
        ξ_prev, ζ_prev = t == 1 ? (0.0, 0.0) : (low.ξ[t-1], low.ζ[t-1])
        @test low.π[t] ≈ low.ξ[t] - (1 - m.α₂) * ξ_prev + ζ_prev / (m.β * m.σ) atol = 1e-13
        @test m.ϑ * low.x[t] ≈ -m.κ * low.ξ[t] - low.ζ[t] + (1 - m.α₁) * ζ_prev / m.β atol = 1e-13
        @test low.ζ[t] >= 0 && low.i[t] >= 0 && low.ζ[t] * low.i[t] == 0
    end
end

@testset "Nakata, Ogaki, Schmidt and Yoo (ECB Working Paper 2220), infinite horizon" begin
    # Their Table 2. The two shocks give x = -7 percent and π = -1 percent a year under discretion.
    p, β, κ = 5 / 6, 0.9925, 0.007
    shocks(α₁, α₂) = (r_L = -0.07 * (1 - p * (1 - α₁)) + 0.0025p, cost_push = -0.0025 * (1 - β * p * (1 - α₂)) + 0.07κ)
    function quarters(α₁, α₂; from = (α₁, α₂))
        (; r_L, cost_push) = shocks(from...)
        plan = commitment_plan(TwoStateModel(; β, σ = 1, κ, ϑ = κ / 8, p, r_L, α₁, α₂); final_date = 60, cost_push)
        return (; expected = 6 + expected_extra_periods(plan), after_eight = 8 + extra_periods(plan)[8])
    end
    @test quarters(0, 0).expected ≈ 10 atol = 0.5              # p. 15 and Figure 6
    @test quarters(0, 0).after_eight == 13                     # p. 15
    @test quarters(1, 0).expected ≈ 18 atol = 0.5              # p. 15
    @test quarters(1, 0).after_eight ≈ 26 atol = 1             # p. 15
    @test quarters(1, 1).expected ≈ 6 atol = 1e-6              # p. 16: about four quarters shorter
    @test quarters(0.15, 0.15).expected > quarters(0, 0).expected > quarters(0.5, 0.5).expected   # Figure 7
    # With the same shock the time at zero falls (Figure F.5).
    @test quarters(1, 0; from = (0, 0)).expected ≈ 6 atol = 1e-6
    @test quarters(0.5, 0; from = (0, 0)).expected ≈ 7.2 atol = 0.3
    @test quarters(0, 1; from = (0, 0)).expected ≈ 10 atol = 0.3
end

end

end
