# The deterministic and the stochastic growth model: the numbers that the chapter prints, and the
# linear and the nonlinear solution against each other.

module TestGrowthModels

using Test, BookCode, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "growth_stochastic", "model.jl"))

"Whether a number agrees with the printed one to the printed number of digits."
agrees(computed, printed; digits = 4) = all(round.(computed; digits) .== printed)

"P⁻¹ with the signs of the chapter: an eigenvector is determined only up to its scale."
chapter_signs(P_inv, printed) = P_inv .* sign.(sum(P_inv .* printed; dims = 2))

@testset "Printed numbers: deterministic model" begin
    p = GrowthParameters()
    steady = steady_state(p)
    @test agrees(steady.K, 3.16; digits = 2)
    @test agrees(steady.C, 1.146; digits = 3)

    B = linearised_system(p)
    @test agrees(B, [1.0352 -0.1023; -0.3625 1.0526])
    solution = solve_linear_re(B; n_jump = 1)
    @test agrees(solution.eigenvalues, [0.85, 1.24]; digits = 2)
    printed = [-1.0759 -0.5462; 1.0547 -0.5861]
    @test agrees(chapter_signs(solution.P_inv, printed), printed)
    @test agrees(solution.Φ, 0.5557)
end

@testset "Printed numbers: stochastic model" begin
    solution = solve_stochastic_growth(GrowthParameters())
    @test agrees(solution.eigenvalues, [0.8512, 0.95, 1.2367])
    printed = [-1.0759 -0.5462 3.5671; 0 0 3.4172; 1.0547 -0.5861 -0.6041]
    @test agrees(chapter_signs(solution.P_inv, printed), printed)
    @test agrees(solution.Φ, [0.5557 0.5728])
end

@testset "Linearisation" begin
    # B has to be the derivative of the nonlinear equations in logs. Solve them for next
    # period's capital and, given expected TFP, consumption.
    p = GrowthParameters(σ = 2.0)
    (; σ, β, δ, α) = p
    (; K, C) = steady_state(p)
    function next(X)
        c, k, a = exp.(X) .* [C, K, 1]
        k′ = a * k^α - c + (1 - δ) * k
        a′ = a^TFP_PERSISTENCE
        c′ = c * (β * (α * a′ * k′^(α - 1) + 1 - δ))^(1 / σ)
        return log.([c′ / C, k′ / K, a′])
    end
    h = 1e-6
    derivative = reduce(hcat, (next(h * e) - next(-h * e)) / 2h for e in eachcol(I(3)))
    @test derivative ≈ stochastic_system(p) rtol = 1e-7
    @test derivative[1:2, 1:2] ≈ linearised_system(p) rtol = 1e-7
end

@testset "Value function iteration" begin
    # With σ = δ = 1 the exact policy function is C = (1-αβ)K^α.
    p = GrowthParameters(σ = 1.0, δ = 1.0)
    vfi = value_function_iteration(p; n_grid = 101)
    @test vfi.policy.(vfi.K) ≈ (1 - p.α * p.β) * vfi.K .^ p.α rtol = 1e-6

    # The linear policy function is the tangent of the nonlinear one at the steady state.
    p = GrowthParameters()
    (; K, C) = steady_state(p)
    policy = value_function_iteration(p).policy
    slope(f) = (f(1.01K) - f(0.99K)) / 0.02K
    @test policy(K) ≈ C rtol = 1e-5
    @test slope(policy) ≈ slope(linear_policy(p)) rtol = 1e-3

    # The nonlinear policy function satisfies the Euler equation away from the steady state.
    for k in K .* [0.3, 0.6, 1.4, 1.7]
        c = policy(k)
        k′ = k^p.α + (1 - p.δ) * k - c
        c′ = policy(k′)
        @test p.β * (c / c′)^p.σ * (p.α * k′^(p.α - 1) + 1 - p.δ) ≈ 1 rtol = 1e-4
    end
end

end
