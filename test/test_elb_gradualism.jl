# Interest-rate smoothing in the two-period model with the effective lower bound: the closed forms
# against backward induction on a grid, the optimality condition published by Nakata and Schmidt
# (2016, FEDS 2016-092, equation A.4), and the loss-minimising weight against a search over weights.

module TestELBGradualism

using Test

include(joinpath(@__DIR__, "..", "models", "elb_gradualism", "model.jl"))

const MODELS = [TwoPeriodGradualism(), TwoPeriodGradualism(; σ = 2), TwoPeriodGradualism(; σ = 0.5),
                TwoPeriodGradualism(; σ = 2, κ = 0.05, ϑ = 0.01, β = 0.97)]
const WEIGHTS = (0.0, 0.005, 0.02, 0.1, 0.25, 0.8)
real_rates(m) = (m.ρ, m.ρ / 2, 0.0, -0.002, -0.01, -0.03)    # no shock, a small one, and large ones
initial_rates(m) = (0.0, m.ρ, 2.5 * m.ρ)

"The minimiser of a convex function on [low, high], on a grid that is refined around the best point."
function grid_minimiser(f, low, high; points = 41, rounds = 12)
    a, b = low, high
    best = a
    for _ in 1:rounds
        grid = range(a, b; length = points)
        best = grid[argmin(f.(grid))]
        a, b = max(low, best - step(grid)), min(high, best + step(grid))
    end
    return best
end

const HIGHEST_RATE = 0.1

"""
The central bank's problem by backward induction, from the equations of the model alone. The bound
is imposed in both periods, and nothing is assumed about where it binds.
"""
function backward_induction(m, w; i₀, r₁)
    (; β, σ, κ, ϑ, ρ) = m
    period_loss(x, π, change) = ((1 - w) * (π^2 + ϑ * x^2) + w * change^2) / 2
    function second_period(i₁)
        loss(i₂) = period_loss(-(i₂ - ρ) / σ, -κ * (i₂ - ρ) / σ, i₂ - i₁)
        i₂ = grid_minimiser(loss, 0.0, HIGHEST_RATE)
        return i₂, loss(i₂)
    end
    function first_period_loss(i₁)
        i₂, continuation = second_period(i₁)
        x₂ = -(i₂ - ρ) / σ
        x₁ = x₂ - (i₁ - κ * x₂ - r₁) / σ
        return period_loss(x₁, κ * x₁ + β * κ * x₂, i₁ - i₀) + β * continuation
    end
    i₁ = grid_minimiser(first_period_loss, 0.0, HIGHEST_RATE)
    return i₁, second_period(i₁)[1]
end

@testset "Gradualism at the effective lower bound" begin

@testset "Closed forms against backward induction" begin
    for m in MODELS, w in WEIGHTS, r₁ in real_rates(m), i₀ in initial_rates(m)
        s = gradualism(m, w; i₀, r₁)
        i₁, i₂ = backward_induction(m, w; i₀, r₁)
        @test s.i₁ ≈ i₁ atol = 2e-6
        @test s.i₂ ≈ i₂ atol = 2e-6
        @test s.i₂ > 0        # the bound never binds in period 2
    end
end

@testset "Outcomes satisfy the equations of the model" begin
    for m in MODELS, w in WEIGHTS, r₁ in real_rates(m)
        (; i₁, i₂, x₁, π₁, x₂, π₂) = gradualism(m, w; i₀ = m.ρ, r₁)
        @test x₁ ≈ x₂ - (i₁ - π₂ - r₁) / m.σ atol = 1e-14
        @test π₁ ≈ m.κ * x₁ + m.β * π₂ atol = 1e-14
        @test x₂ ≈ -(i₂ - m.ρ) / m.σ atol = 1e-14
        @test π₂ ≈ m.κ * x₂ atol = 1e-14
    end
end

@testset "The published optimality condition" begin
    # Equation (A.4) with (A.2), (A.5) and (A.6) inserted. Their σ is our 1/σ, their λ our ϑ and
    # their α our w; ϕ is the multiplier on the bound.
    for m in MODELS, w in WEIGHTS, r₁ in real_rates(m), i₀ in initial_rates(m)
        s = gradualism(m, w; i₀, r₁)
        σ, h = 1 / m.σ, 1e-3
        next(i₁) = (i₂ = m.ρ + carry_over(m, w) * (i₁ - m.ρ); (; y = -σ * (i₂ - m.ρ), π = -m.κ * σ * (i₂ - m.ρ)))
        dy, dπ = (next(s.i₁ + h).y - next(s.i₁).y) / h, (next(s.i₁ + h).π - next(s.i₁).π) / h
        target = m.ϑ * s.x₁ + m.κ * s.π₁
        ϕ = w * (1 + m.β) * s.i₁ - w * i₀ - m.β * w * s.i₂ + m.β * (1 - w) * dπ * s.π₁ +
            (1 - w) * (dy + σ * dπ - σ) * target
        @test s.i₁ > 0 ? isapprox(ϕ, 0; atol = 1e-14) : ϕ >= -1e-14
    end
end

@testset "Where the bound binds in period 1" begin
    for m in MODELS, w in WEIGHTS[2:end], r₁ in real_rates(m)
        kink = highest_binding_initial_rate(m, w, r₁)
        r₁ >= 0 && @test kink < 0
        if kink > 0
            @test gradualism(m, w; i₀ = 0.999 * kink, r₁).i₁ == 0
            @test gradualism(m, w; i₀ = 1.001 * kink, r₁).i₁ > 0
        end
    end
end

@testset "Commitment against a search over both interest rates" begin
    for m in MODELS, r₁ in (0.0, -0.002, -0.01, -0.03)
        s = commitment_outcome(m, r₁)
        loss(i₁, i₂) = social_loss(m, outcomes(m, i₁, i₂, r₁))
        best_i₁(i₂) = grid_minimiser(i₁ -> loss(i₁, i₂), 0.0, HIGHEST_RATE)
        i₂ = grid_minimiser(i₂ -> loss(best_i₁(i₂), i₂), 0.0, HIGHEST_RATE)
        @test best_i₁(i₂) ≈ s.i₁ atol = 2e-6
        @test i₂ ≈ s.i₂ atol = 2e-6
    end
end

@testset "The weight that minimises society's loss" begin
    for m in MODELS, r₁ in (-0.002, -0.01, -0.015), i₀ in (0.1 * m.ρ, m.ρ, 2 * m.ρ)
        w = loss_minimising_weight(m; i₀, r₁)
        loss(w) = social_loss(m, gradualism(m, w; i₀, r₁))
        grid = range(0, 0.999; length = 20_000)
        @test abs(grid[argmin(loss.(grid))] - w) <= step(grid)
        @test loss(w) < loss(0.0)
        # The commitment outcome is attained if and only if the bound binds at the commitment weight.
        attained = loss(w) ≈ social_loss(m, commitment_outcome(m, r₁))
        @test attained == (commitment_weight(m, r₁) <= largest_binding_weight(m; i₀, r₁))
    end
end

@testset "First-order gain after a large shock, second-order cost after the others" begin
    for m in MODELS
        change(w, r₁, i₀) = social_loss(m, gradualism(m, w; i₀, r₁)) - social_loss(m, gradualism(m, 0.0; i₀, r₁))
        w = 1e-7
        @test change(2w, -0.01, m.ρ) / change(w, -0.01, m.ρ) ≈ 2 rtol = 0.01
        @test change(w, -0.01, m.ρ) < 0
        for (r₁, i₀) in ((m.ρ / 2, m.ρ), (m.ρ, 0.0))
            @test change(2w, r₁, i₀) / change(w, r₁, i₀) ≈ 4 rtol = 0.01
            @test change(w, r₁, i₀) > 0
        end
        @test social_loss(m, gradualism(m, 0.3; i₀ = m.ρ, r₁ = m.ρ)) < 1e-30
    end
end

@testset "A second calibration" begin
    # Rounded values at other parameters, with a smoothing weight of 0.25 and a shock of -3.22 percent a quarter.
    m = TwoPeriodGradualism(; β = 0.99, κ = 0.2, ϑ = 0.02, ρ = 0.0075)
    @test 400 * gradualism(m, 0.25; i₀ = 0, r₁ = m.ρ).i₁ ≈ 1.74 atol = 0.01
    @test 400 * gradualism(m, 0.25; i₀ = 0, r₁ = m.ρ / 2).i₁ ≈ 1.44 atol = 0.01
    @test 400 * highest_binding_initial_rate(m, 0.25, -0.0322) ≈ 3.24 atol = 0.02
    s = gradualism(m, 0.25; i₀ = m.ρ, r₁ = -0.0322)
    @test [400 * s.i₁, 400 * s.i₂, 100 * s.x₁, 400 * s.π₁, 100 * s.x₂, 400 * s.π₂] ≈
          [0, 0.46, -2.46, -1.46, 0.64, 0.51] atol = 0.02
end

end

end
