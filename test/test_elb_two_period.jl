# The two-period model at the effective lower bound: every closed form against a direct numerical
# solution, at several values of the parameters.

module TestELBTwoPeriod

using Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "elb_two_period", "model.jl"))

const SHOCKS = (-0.03, -0.015, -0.01, -0.001, 0.0, 0.004)
"The model at the default and at other parameters, with κ and ϑ unrelated to each other."
models(r₁) = [TwoPeriodModel(; r₁), TwoPeriodModel(; r₁, σ = 2), TwoPeriodModel(; r₁, σ = 0.5),
              TwoPeriodModel(; r₁, σ = 2, κ = 0.05, ϑ = 0.2), TwoPeriodModel(; r₁, σ = 0.5, κ = 0.4, ϑ = 0.01, β = 0.97)]
const MODELS = reduce(vcat, models.(SHOCKS))

"The minimiser of `f` on [low, high] by repeated search on a grid of 41 points."
function grid_minimiser(f, low, high; rounds = 14)
    best = low
    for _ in 1:rounds
        grid = range(low, high; length = 41)
        best = grid[argmin(f.(grid))]
        step = 2 * Base.step(grid)
        low, high = max(low, best - step), min(high, best + step)
    end
    return best
end

"The largest error in the four equations of the private sector, written out."
function largest_error(m, s)
    (; β, σ, κ, ρ, r₁) = m
    (; i, x, π) = s
    return maximum(abs, [x[1] - x[2] + (i[1] - π[2] - r₁) / σ, π[1] - κ * x[1] - β * π[2],
                         x[2] + (i[2] - ρ) / σ, π[2] - κ * x[2]])
end

same_outcome(a, b; atol = 1e-10) =
    all(isapprox(a[name], b[name]; atol) for name in (:i, :x, :π))

"A root of an increasing function."
function bisection(f, low, high)
    for _ in 1:60
        middle = (low + high) / 2
        f(middle) > 0 ? (high = middle) : (low = middle)
    end
    return (low + high) / 2
end

"Rules and coefficients to test. The inertial rules start from ρ."
rules(m) = [TaylorRule(), TaylorRule(; ϕ_π = 4), PriceLevelRule(), PriceLevelRule(; ϕ_pl = 0.4),
            InertialRule(; i₀ = m.ρ), InertialRule(; ρ_i = 0.8, i₀ = m.ρ), InertialRule(; i₀ = 0),
            NotionalInertialRule(; n₀ = m.ρ), NotionalInertialRule(; ρ_i = 0.8, n₀ = m.ρ), NotionalInertialRule(; n₀ = 0),
            ReifschneiderWilliamsRule(), ReifschneiderWilliamsRule(; α_z = 1), ReifschneiderWilliamsRule(; α_z = 0.2, ϕ_π = 3)]

"The Taylor rule with the constant intercept ρ."
struct ConstantInterceptRule
    ϕ_π::Float64
end
notional_rates(rule::ConstantInterceptRule, m, s) = m.ρ .+ rule.ϕ_π * s.π

@testset "Two-period model at the effective lower bound" begin

@testset "Outcomes satisfy the equations of the model" begin
    for m in MODELS, s in (discretion(m), commitment(m), outcome(m, 0.003, 0.017))
        @test largest_error(m, s) < 1e-15
        @test all(>=(0), s.i)
    end
end

@testset "Discretion against backward induction" begin
    for m in MODELS
        (; β, σ, κ, ϑ, ρ, r₁) = m
        # The loss of period t when the central bank takes the next period as given.
        period_loss(i, r, x_next, π_next) =
            (x = x_next - (i - π_next - r) / σ; ((κ * x + β * π_next)^2 + ϑ * x^2) / 2)
        i₂ = grid_minimiser(i -> period_loss(i, ρ, 0, 0), 0, 0.05)
        x₂ = -(i₂ - ρ) / σ
        i₁ = grid_minimiser(i -> period_loss(i, r₁, x₂, κ * x₂), 0, 0.05)
        @test same_outcome(discretion(m), outcome(m, i₁, i₂); atol = 1e-7)
        if r₁ < 0
            @test discretion(m).x[1] ≈ r₁ / σ
            @test discretion(m).π[1] ≈ κ * r₁ / σ
            @test loss(m, discretion(m)) ≈ (ϑ + κ^2) * (r₁ / σ)^2 / 2
        end
    end
end

@testset "Commitment against direct minimisation of the loss" begin
    for m in MODELS
        # For each i₂ the best i₁, and then the best i₂: the loss is convex in both rates.
        best_i₁(i₂) = grid_minimiser(i₁ -> loss(m, outcome(m, i₁, i₂)), 0, 0.12)
        i₂ = grid_minimiser(i₂ -> loss(m, outcome(m, best_i₁(i₂), i₂)), 0, 0.05)
        s = commitment(m)
        @test same_outcome(s, outcome(m, best_i₁(i₂), i₂); atol = 1e-6)
        # No pair of rates on a grid does better.
        grid = 0:0.0005:0.04
        @test loss(m, s) <= minimum(loss(m, outcome(m, a, b)) for a in grid, b in grid) + 1e-18
    end
end

@testset "First-order conditions of commitment and the four cases" begin
    for m in MODELS
        (; β, σ, κ, ϑ, ρ, r₁) = m
        s = commitment(m)
        (; ξ, ζ) = multipliers(m, s)
        # The Lagrangian, whose derivatives in x₁, x₂, π₁, π₂ are zero at the solution.
        function lagrangian(x₁, x₂, π₁, π₂)
            slack = [x₂ + (π₂ + r₁) / σ - x₁, ρ / σ - x₂]
            supply = [π₁ - κ * x₁ - β * π₂, π₂ - κ * x₂]
            return -(π₁^2 + ϑ * x₁^2 + β * (π₂^2 + ϑ * x₂^2)) / 2 + dot([1, β], ξ .* supply + ζ .* slack)
        end
        at = [s.x; s.π]
        for k in 1:4
            step = 1e-4 * (1:4 .== k)
            @test abs(lagrangian((at + step)...) - lagrangian((at - step)...)) / 2e-4 < 1e-12
        end
        @test all(>=(-1e-15), ζ)
        @test maximum(abs, ζ .* s.i) < 1e-15
        # Which case it is.
        binds = s.i .== 0
        expected = r₁ > 0 ? [false, false] : r₁ == 0 ? [true, false] : [true, r₁ <= two_period_bound_threshold(m)]
        @test binds == expected
        if all(binds)
            (; η_L, η_r) = promise_effects(m)
            @test ζ[2] ≈ -η_L * (ρ + η_r * r₁) / (β * σ)
        end
        # The other candidates fail: with the bound binding in both periods ζ₂ < 0 above the threshold,
        # and with the bound slack in both the loss is zero, which needs i₁ = r₁.
        r₁ > two_period_bound_threshold(m) && @test multipliers(m, outcome(m, 0.0, 0.0)).ζ[2] < 0
        A = [-κ 1 0 -β; 0 0 -κ 1; ϑ κ 0 0; 0 κ ϑ κ]     # the conditions with ζ₁ = ζ₂ = 0
        @test abs(det(A)) > 1e-8
        @test largest_error(m, (; i = [r₁, ρ], x = zeros(2), π = zeros(2))) < 1e-15
        # The case with the bound slack in period 1 and binding in period 2, for any r₁: with ζ₁ = 0,
        # the solution has a negative multiplier ζ₂.
        x₂ = ρ / σ
        π₁ = ϑ * β * κ * x₂ / (ϑ + κ^2)          # from π₁ = κx₁ + βπ₂ and ϑx₁ + κπ₁ = 0
        s₂ = (; x = [-κ * π₁ / ϑ, x₂], π = [π₁, κ * x₂])
        ζ₂ = multipliers(m, s₂).ζ
        @test abs(ζ₂[1]) < 1e-15 && ζ₂[2] < 0
    end
end

@testset "Closed forms of commitment" begin
    for m in MODELS
        (; β, σ, κ, ϑ, ρ, r₁) = m
        two_period_bound_threshold(m) < r₁ < 0 || continue
        (; η_x, η_π, η_L, η_r) = promise_effects(m)
        s, d = commitment(m), discretion(m)
        @test s.i[2] ≈ ρ + η_r * r₁
        @test s.x[2] ≈ -η_r * r₁ / σ
        @test s.π[2] ≈ -κ * η_r * r₁ / σ
        @test s.x[1] ≈ β * (ϑ + κ^2 + κ * η_π) / η_L * r₁ / σ
        @test s.π[1] ≈ β * κ^2 * (κ - ϑ / σ) / η_L * r₁ / σ rtol = 1e-8
        @test r₁ / σ < s.x[1] < 0 < s.x[2]
        @test sign(s.π[1]) == -sign(κ - ϑ / σ)
        @test loss(m, s) ≈ loss(m, d) * (1 - (ϑ * η_x + κ * η_π)^2 / (η_L * (ϑ + κ^2)))
        @test multipliers(m, s).ζ[1] ≈ -β * ((ϑ + κ^2)^2 + β * ϑ * κ^2) / η_L * r₁ / σ
        @test loss(m, s) ≈ -multipliers(m, s).ζ[1] * r₁ / σ / 2
        # The loss as a function of i₂, and where marginal cost and benefit are equal.
        for i₂ in 0:0.002:0.02
            @test loss(m, outcome(m, 0.0, i₂)) ≈ loss(m, s) + η_L / (2σ^2) * (i₂ - s.i[2])^2
            (; cost, benefit) = promise_costs_and_benefits(m, i₂)
            slope = (loss(m, outcome(m, 0.0, i₂ + 1e-4)) - loss(m, outcome(m, 0.0, i₂ - 1e-4))) / 2e-4
            @test benefit - cost ≈ slope atol = 1e-12
        end
        (; cost, benefit) = promise_costs_and_benefits(m, s.i[2])
        @test cost ≈ benefit
        @test promise_costs_and_benefits(m, ρ).cost ≈ 0 atol = 1e-16
    end
end

@testset "Time inconsistency" begin
    m = TwoPeriodModel()
    plan = commitment(m)
    # In period 2 the best the central bank can do is i₂ = ρ, whatever it announced.
    best = grid_minimiser(i₂ -> period_losses(m, outcome(m, 0.0, i₂))[2], 0, 0.05)
    @test best ≈ m.ρ atol = 1e-8
    @test period_losses(m, plan)[2] > period_losses(m, discretion(m))[2] == 0
    @test period_losses(m, plan)[1] < period_losses(m, discretion(m))[1]
end

@testset "Equilibria under the rules" begin
    for m in MODELS, rule in rules(m)
        solutions = rule_equilibria(rule, m)
        @test length(solutions) == 1
        @test all(>(0), rule_determinants(rule, m))
        s = only(solutions)
        @test largest_error(m, s) < 1e-15
        @test s.i ≈ max.(0, notional_rates(rule, m, s)) atol = 1e-15
        # A search that does not use the regimes: the sign changes of iₜ - max(0, nₜ).
        excess₂(i₁, i₂) = i₂ - max(0, notional_rates(rule, m, outcome(m, i₁, i₂))[2])
        excess₁(i₁, i₂) = i₁ - max(0, notional_rates(rule, m, outcome(m, i₁, i₂))[1])
        i₂_given(i₁) = bisection(i₂ -> excess₂(i₁, i₂), -1e-9, 1.0)
        found = [excess₁(i₁, i₂_given(i₁)) for i₁ in range(-1e-9, 0.05; length = 60)]
        @test count(found[1:(end - 1)] .* found[2:end] .< 0) == 1
        i₁ = bisection(i₁ -> excess₁(i₁, i₂_given(i₁)), -1e-9, 0.05)
        @test s.i ≈ [i₁, i₂_given(i₁)] atol = 1e-8
    end
end

@testset "The Taylor rule gives the outcome of discretion" begin
    for m in MODELS, ϕ_π in (0.5, 1.5, 4)
        m.r₁ < 0 && @test same_outcome(rule_equilibrium(TaylorRule(; ϕ_π), m), discretion(m))
    end
end

@testset "Closed forms of the rules when the bound binds in period 1 only" begin
    ϕ = 1.5
    for m in MODELS
        (; β, σ, κ, ρ, r₁) = m
        r₁ < 0 || continue
        (; η_π) = promise_effects(m)
        closed_forms = [
            PriceLevelRule(; ϕ_pl = ϕ) => -ϕ * κ * r₁ / σ / (σ + ϕ * (κ + η_π)),
            [InertialRule(; ρ_i, i₀ = ρ) => ρ_i * ρ / (σ + (1 - ρ_i) * ϕ * κ) for ρ_i in (0.3, 0.5)]...,
            [NotionalInertialRule(; ρ_i, n₀ = ρ) =>
             ρ_i * (1 - ρ_i) * (ρ - (1 + ϕ * κ / σ) * r₁) / (σ + (1 - ρ_i) * ϕ * (κ + ρ_i * η_π)) for ρ_i in (0.3, 0.5)]...,
            [ReifschneiderWilliamsRule(; α_z) =>
             -α_z * (1 + ϕ * κ / σ) * r₁ / (σ + ϕ * (κ + α_z * η_π)) for α_z in (0.2, 0.5, 1)]...]
        for (rule, x₂) in closed_forms
            s = rule_equilibrium(rule, m)
            s.i[1] == 0 < s.i[2] && @test s.x[2] ≈ x₂
        end
    end
end

@testset "Determinants of the regimes" begin
    for m in models(-0.01), ϕ in (0.5, 1.5, 6), ρ_i in (0.3, 0.8)
        (; σ, κ) = m
        (; η_π) = promise_effects(m)
        h, g = ϕ * κ / σ, (1 - ρ_i) * ϕ * κ / σ
        spill = η_π / κ
        # Bound binds in period 1 only, never, in both periods, in period 2 only.
        @test rule_determinants(TaylorRule(; ϕ_π = ϕ), m) ≈ [1 + h, (1 + h)^2, 1, 1 + h]
        @test rule_determinants(PriceLevelRule(; ϕ_pl = ϕ), m) ≈
              [1 + h * (1 + spill), 1 + h * (2 + spill) + h^2, 1, 1 + h]
        @test rule_determinants(InertialRule(; ϕ_π = ϕ, ρ_i, i₀ = 0), m) ≈ [1 + g, (1 + g)^2 + ρ_i * g * spill, 1, 1 + g]
        @test rule_determinants(NotionalInertialRule(; ϕ_π = ϕ, ρ_i, n₀ = 0), m) ≈
              [1 + g + ρ_i * g * spill, (1 + g)^2 + ρ_i * g * spill, 1, 1 + g]
        @test rule_determinants(ReifschneiderWilliamsRule(; ϕ_π = ϕ, α_z = 0.5), m) ≈
              [1 + h + 0.5 * h * spill, (1 + h)^2, 1, 1 + h]
    end
end

@testset "The Reifschneider-Williams rule and commitment" begin
    for m in MODELS, ϕ_π in (1.2, 1.5, 3)
        two_period_bound_threshold(m) < m.r₁ < 0 || continue
        rule = ReifschneiderWilliamsRule(; ϕ_π, α_z = commitment_coefficient(m; ϕ_π))
        @test same_outcome(rule_equilibrium(rule, m), commitment(m))
    end
    share(m, α_z) = loss(m, rule_equilibrium(ReifschneiderWilliamsRule(; α_z), m)) / loss(m, discretion(m))
    for r₁ in (-0.015, -0.01)
        m = TwoPeriodModel(; r₁)
        @test commitment_coefficient(m) ≈ 0.495 atol = 5e-4
        @test loss(m, commitment(m)) / loss(m, discretion(m)) ≈ 0.280 atol = 5e-4
        @test share(m, 0.5) ≈ 0.280 atol = 5e-4
    end
    # As prices become rigid the coefficient goes to 1/(1+β).
    @test commitment_coefficient(TwoPeriodModel(; κ = 1e-7, ϑ = 1e-7 / 9)) ≈ 1 / 1.99 atol = 1e-5
end

@testset "A price-level target makes up less than commitment, whatever its coefficient" begin
    for m in MODELS
        two_period_bound_threshold(m) < m.r₁ < 0 || continue
        (; η_x, η_r) = promise_effects(m)
        @test 1 / (1 + m.β + η_x) < η_r
        for ϕ_pl in (0.5, 1.5, 10, 1e4)
            @test rule_equilibrium(PriceLevelRule(; ϕ_pl), m).x[2] < commitment(m).x[2]
        end
    end
end

@testset "With a constant intercept the bound binds only after a very large shock" begin
    for m in models(-0.01)
        (; β, σ, κ, ϑ, ρ) = m
        threshold = -ρ * σ / (1.5 * κ)
        first_rate(r₁) = rule_equilibrium(ConstantInterceptRule(1.5), TwoPeriodModel(; β, σ, κ, ϑ, ρ, r₁)).i[1]
        @test first_rate(threshold * 1.001) == 0
        @test first_rate(threshold * 0.999) > 0
    end
    @test -TwoPeriodModel().ρ / (1.5 * TwoPeriodModel().κ) ≈ -0.039 atol = 2e-4
end

@testset "A second calibration" begin
    # Interest rates and inflation in percent a year, output gaps in percent, to two decimals.
    m = TwoPeriodModel(; β = 1 / 1.0075, κ = 0.2, ϑ = 0.02, ρ = 0.0075, r₁ = -0.01275)
    known = [discretion(m) => (0, 3.00, -1.275, 0, -1.02, 0),
             commitment(m) => (0, 0.97, -0.67, 0.51, -0.13, 0.41),
             rule_equilibrium(TaylorRule(), m) => (0, 3.00, -1.275, 0, -1.02, 0),
             rule_equilibrium(InertialRule(; i₀ = m.ρ), m) => (0, 1.70, -0.88, 0.33, -0.45, 0.26),
             rule_equilibrium(NotionalInertialRule(; n₀ = m.ρ), m) => (0, 1.17, -0.73, 0.46, -0.22, 0.37),
             rule_equilibrium(PriceLevelRule(; ϕ_pl = 1), m) => (0, 2.38, -1.09, 0.16, -0.75, 0.12),
             rule_equilibrium(ReifschneiderWilliamsRule(), m) => (0, 0.96, -0.66, 0.51, -0.13, 0.41)]
    for (s, numbers) in known
        @test [400 * s.i; 100 * s.x; 400 * s.π] ≈ collect(numbers) atol = 0.011
    end
    @test loss(m, discretion(m)) ≈ 4.88e-6 atol = 1e-8
    @test loss(m, commitment(m)) ≈ 1.26e-6 atol = 1e-8
    s = rule_equilibrium(NotionalInertialRule(; n₀ = m.ρ), m)
    @test 400 * notional_rates(NotionalInertialRule(; n₀ = m.ρ), m, s)[1] ≈ -1.21 atol = 0.01
end

end

end
