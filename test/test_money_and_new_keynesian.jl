# The models behind the figures on money demand, trend inflation, prior densities, determinacy and
# optimal policy: the numbers that the chapters print, and each closed form against a second
# solution of the same model.

module TestMoneyAndNewKeynesian

"Whether a number agrees with the printed one to the printed number of digits."
printed_as(computed, printed; digits) = round(computed; digits) == printed

"The root of an increasing function between `low` and `high`, by bisection."
function find_root(f, low, high)
    for _ in 1:100
        middle = (low + high) / 2
        f(middle) < 0 ? (low = middle) : (high = middle)
    end
    return (low + high) / 2
end

module TestMoneyDemand

using Test
import ..find_root, ..printed_as

include(joinpath(@__DIR__, "..", "models", "miu_money_demand", "model.jl"))

@testset "Money demand" begin
    p = MoneyDemandParameters()
    (; a, b, c) = p
    utility(c, m) = (a * c^(1 - b) + (1 - a) * m^(1 - b))^(1 / (1 - b))
    h = 1e-5
    for i in (0.01, 0.1, 0.4, 1.8)
        m = money_demand(i, p)
        # The marginal rate of substitution is the opportunity cost of money.
        u_m = (utility(c, m + h) - utility(c, m - h)) / 2h
        u_c = (utility(c + h, m) - utility(c - h, m)) / 2h
        @test u_m / u_c ≈ i / (1 + i) rtol = 1e-7
        @test interest_rate(m, p) ≈ i
    end
    @test_throws "No interest rate" interest_rate(0.4, p)
end

@testset "Printed numbers: Lucas's welfare cost at an interest rate of 10 percent" begin
    B, Υ = 0.0018, 0.1 / 1.1
    @test printed_as(sqrt(B * Υ), 0.013; digits = 3)
    # The cost w makes u(1+w, m) equal to u(1, ∞): (1+w)φ(m/(1+w)) = 1, with φ(x) = 1/(1 + B/x).
    m = sqrt(B / Υ)
    w = find_root(w -> (1 + w) / (1 + B * (1 + w) / m) - 1, 0, 1)
    @test 1 + w ≈ 1 / (1 - sqrt(B * Υ))
end

end

module TestTrendInflation

using Test
import ..find_root

include(joinpath(@__DIR__, "..", "models", "nk_trend_inflation", "model.jl"))

"""
The steady state from the distribution of prices. A share (1-ϕ)ϕ^k of the firms set their price
k quarters ago, and it has lost value since: relative to the price level it is q(1+π̄)^(-k).
"""
function steady_state_from_cohorts(π̄, p; cohorts = 0:3000)
    (; ϵ, ϕ, β) = p
    shares = (1 - ϕ) * ϕ .^ cohorts
    erosion = (1 + π̄) .^ (-cohorts)
    q = sum(shares .* erosion .^ (1 - ϵ))^(1 / (ϵ - 1))     # the price index equals 1
    dispersion = sum(shares .* (q * erosion) .^ (-ϵ))
    # A firm sets q = ϵ/(ϵ-1) × expected discounted marginal cost, weighted by demand.
    weights = (ϕ * β) .^ cohorts
    marginal_cost = q * (ϵ - 1) / ϵ * sum(weights .* erosion .^ (1 - ϵ)) / sum(weights .* erosion .^ (-ϵ))
    return (; reset_inflation = q * (1 + π̄) - 1, dispersion, marginal_cost)
end

@testset "Steady state with trend inflation" begin
    p = CalvoParameters()
    (; ϵ, ϕ, β) = p
    flexible = (ϵ - 1) / ϵ
    for π̄ in (-0.02, -0.005, 0.0, 0.001, 0.01, 0.02)
        steady, cohorts = steady_state(π̄, p), steady_state_from_cohorts(π̄, p)
        @test steady.reset_inflation ≈ cohorts.reset_inflation atol = 1e-9
        @test steady.dispersion ≈ cohorts.dispersion rtol = 1e-9
        @test steady.marginal_cost ≈ cohorts.marginal_cost rtol = 1e-9
    end
    @test_throws "no steady state" steady_state(0.03, p)

    # What the chapter says about the figures.
    steady = steady_state(0.0, p)
    @test steady.reset_inflation ≈ 0 atol = 1e-12
    @test steady.dispersion ≈ 1
    @test steady.marginal_cost ≈ flexible
    below, above = steady_state.(-0.02:0.001:-0.001, Ref(p)), steady_state.(0.001:0.001:0.02, Ref(p))
    @test all(getfield.(below, :reset_inflation) .< -0.02:0.001:-0.001)
    @test all(getfield.(above, :reset_inflation) .> 0.001:0.001:0.02)
    @test issorted(getfield.(below, :dispersion); rev = true)
    @test issorted(getfield.(above, :dispersion))
    @test all(getfield.(below, :marginal_cost) .< flexible)

    # Printed: marginal cost is slightly above its flexible-price value for inflation below
    # about 0.2 percent per quarter.
    threshold = find_root(π̄ -> flexible - steady_state(π̄, p).marginal_cost, 0.001, 0.02)
    @test round(100 * threshold; digits = 1) == 0.2
    # Printed: with σ = φ = 1, output is below its flexible-price level for inflation above
    # about 0.1 percent per quarter. Output is proportional to (m̄c̄/v̄ᵖ)^(1/2).
    output(π̄) = (s = steady_state(π̄, p); sqrt(s.marginal_cost / s.dispersion))
    threshold = find_root(π̄ -> sqrt(flexible) - output(π̄), 0.0005, 0.02)
    @test round(100 * threshold; digits = 1) == 0.1
end

end

module TestPriorDensities

using Test

include(joinpath(@__DIR__, "..", "models", "prior_densities", "model.jl"))

"The integral of f over [low, high], by the midpoint rule."
function integral(f, low, high; n = 200_000)
    width = (high - low) / n
    return width * sum(f(low + (i - 0.5) * width) for i in 1:n)
end

@testset "Prior densities" begin
    for (μ, σ²) in [(0, 0.2), (0, 5), (-2, 0.5)]
        density(x) = normal_density(x; μ, σ²)
        @test integral(density, -40, 40) ≈ 1
        @test integral(x -> x * density(x), -40, 40) ≈ μ atol = 1e-8
        @test integral(x -> (x - μ)^2 * density(x), -40, 40) ≈ σ²
    end
    for (k, θ) in [(1, 2), (2, 2), (3, 2), (5, 1), (9, 0.5)]
        density(x) = gamma_density(x; k, θ)
        @test integral(density, 0, 100) ≈ 1 rtol = 1e-6
        @test integral(x -> x * density(x), 0, 100) ≈ k * θ rtol = 1e-6
    end
    for (α, β) in [(0.5, 0.5), (5, 1), (1, 3), (2, 2), (2, 5)]
        # Substituting x = sin(z)² removes the infinite density at 0 and 1.
        density(z) = beta_density(sin(z)^2; α, β) * 2 * sin(z) * cos(z)
        @test integral(density, 0, π / 2) ≈ 1 rtol = 1e-6
        @test integral(z -> sin(z)^2 * density(z), 0, π / 2) ≈ α / (α + β) rtol = 1e-6
    end
    @test_throws "multiple of 1/2" gamma_function(0.3)
end

end

module TestDeterminacyRegion

using Test, BookCode, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "nk_determinacy", "model.jl"))

@testset "Determinacy region" begin
    p = DeterminacyParameters()
    (; β, σ, κ) = p
    for ϕ_y in 0:0.1:2, ϕ_π in 0.005:0.01:2
        A = system_matrix(ϕ_π, ϕ_y, p)
        # The chapter's other form of the model, EₜXₜ₊₁ = C Xₜ with Xₜ = (πₜ, ỹₜ).
        C = [1/β            -κ/β
             (ϕ_π-1/β)/σ    1+ϕ_y/σ+κ/(σ*β)]
        @test sort(abs.(eigvals(C))) ≈ sort(1 ./ abs.(eigvals(A)))
        unique = ϕ_π > smallest_inflation_response(ϕ_y, p)
        @test determinacy(eigvals(C), 2) == (unique ? :unique : :indeterminate)
    end
end

end

module TestOptimalPolicy

using Test, BookCode, LinearAlgebra
import ..printed_as

include(joinpath(@__DIR__, "..", "models", "nk_optimal_policy", "model.jl"))

@testset "Optimal policy: calibration" begin
    p = OptimalPolicyParameters()
    (; κ, ϑ) = slope_and_weight(p)
    @test printed_as(κ, 0.172; digits = 3)
    @test printed_as(ϑ, 0.019; digits = 3)
end

@testset "Optimal policy: discretion and commitment, ρ_u = $ρ_u" for ρ_u in (0.0, 0.8)
    p = OptimalPolicyParameters()
    (; β) = p
    (; κ, ϑ) = slope_and_weight(p)
    u = ρ_u .^ (0:12)
    under_discretion, under_commitment = discretion(u, p; ρ_u), commitment(u, p; ρ_u)

    # Discretion as a linear rational expectations model: πₜ is the jump variable, uₜ the
    # state, and the targeting rule is xₜ = -(κ/ϑ)πₜ.
    B = [(1+κ^2/ϑ)/β  -1/β
         0            ρ_u]
    path = impulse_responses(solve_linear_re(B; n_jump = 1), [1.0]; periods = 12)
    @test path[:, 1] ≈ under_discretion.π atol = 1e-12
    @test -κ / ϑ * path[:, 1] ≈ under_discretion.x atol = 1e-12

    # Commitment: the targeting rule is xₜ = xₜ₋₁ - (κ/ϑ)πₜ, so xₜ₋₁ is a second state.
    B = [(1+κ^2/ϑ)/β  -κ/β  -1/β
         -κ/ϑ         1     0
         0            0     ρ_u]
    path = impulse_responses(solve_linear_re(B; n_jump = 1), [0.0, 1.0]; periods = 13)
    @test path[1:13, 1] ≈ under_commitment.π atol = 1e-12
    @test path[2:14, 2] ≈ under_commitment.x atol = 1e-12

    # What the chapter says about the figures.
    @test 0 < under_commitment.π[1] < under_discretion.π[1] < 1 / (1 - β * ρ_u)
    @test under_discretion.x[1] < under_commitment.x[1] < 0
    @test all(under_commitment.x[3:end] .< under_discretion.x[3:end])
    @test commitment(ρ_u .^ (0:200), p; ρ_u).p̌[end] ≈ 0 atol = 1e-12    # the price level returns
end

end

end
