# Unconventional policy at the effective lower bound: the condition for a unique solution against the
# determinants and against a search over regimes, the closed forms, and Proposition 8 of Ascari and
# Mavroeidis (2022), who write ξ for α_u, ψ for ϕ_π, λ for κ and σ for our 1/σ.

module TestELBUnconventionalPolicy

using Test, LinearAlgebra, Random

include(joinpath(@__DIR__, "..", "models", "elb_unconventional_policy", "model.jl"))

const CALIBRATIONS = [(;), (σ = 2.0, κ = 0.02), (σ = 0.4, κ = 0.3, β = 0.97)]
const RESPONSES = [0.2, 0.5, 0.7, 0.9, 1.1, 1.5, 2.0, 5.0]
const WEIGHTS = 0.0:0.09:0.99
policy(calibration, ϕ_π, α_u; ϕ_y = 0.0) =
    UnconventionalPolicyModel(; conventional = NewKeynesianModel(; calibration..., ϕ_π, ϕ_y), α_u)

"The largest error in the model's equations, written out state by state."
function largest_error(m, P, r, s)
    (; β, σ, κ, ϕ_π, ϕ_y) = m.conventional
    Eπ, Ex = P * s.π, P * s.x
    notional = -log(β) .+ ϕ_π .* s.π .+ ϕ_y .* s.x
    rate = (1 - m.α_u) .* max.(0, notional) .+ m.α_u .* notional
    return maximum([abs.(s.x - Ex + (rate - Eπ - r) / σ); abs.(s.π - β * Eπ - κ * s.x);
                    abs.(s.i - max.(0, notional)); abs.(s.i_n - notional)])
end

@testset "Unconventional policy at the effective lower bound" begin

@testset "Solutions satisfy the equations; the limits α_u = 0 and α_u = 1" begin
    for calibration in CALIBRATIONS, ϕ_π in (0.6, 1.5), ϕ_y in (0.0, 0.25), p in (0.5, 0.8), q in (0.9, 1), r_L in (-0.01, 0.008)
        P, r = transition_matrix(p, q), [r_L, -log(get(calibration, :β, 0.99))]
        for α_u in (0.0, 0.4, 0.8, 1.0)
            m = policy(calibration, ϕ_π, α_u; ϕ_y)
            @test all(s -> largest_error(m, P, r, s) < 1e-11, msv_solutions(m, P, r))
        end
        none, full = policy(calibration, ϕ_π, 0.0; ϕ_y), policy(calibration, ϕ_π, 1.0; ϕ_y)
        found, expected = msv_solutions(none, P, r), msv_solutions(none.conventional, P, r)
        @test [s.regimes for s in found] == [s.regimes for s in expected]
        @test all(a.π ≈ b.π for (a, b) in zip(found, expected))
        # At α_u = 1 the one solution is that of the linear model.
        linear = regime_matrix(none.conventional, P, [true, true]) \ (r .- steady_state_rate(none.conventional))
        @test only(msv_solutions(full, P, r)).π ≈ linear
    end
end

"The determinant when the response to inflation is a_L in the low and a_H in the normal state."
function factored_determinant(a_L, a_H, bound, share_low)
    return share_low * (a_L - 1) * (a_H - bound) + (1 - share_low) * (a_L - bound) * (a_H - 1)
end

@testset "Determinants, and the condition for every p and q" begin
    for calibration in CALIBRATIONS, ϕ_π in RESPONSES, α_u in WEIGHTS, p in 0.05:0.1:0.95, q in (0.15, 0.5, 0.83, 0.97, 1)
        m, P = policy(calibration, ϕ_π, α_u), transition_matrix(p, q)
        bound, share_low = passive_rule_bound(m.conventional, p + q - 1), (1 - q) / (2 - p - q)
        a = [ϕ_π * pass_through(m, pir) for pir in regime_combinations(2)]
        @test regime_determinants(m, P) ≈ [factored_determinant(a_L, a_H, bound, share_low) for (a_L, a_H) in a] atol = 1e-8
        @test same_sign(m, P) == unique_for_every_real_rate(m, p + q - 1)
    end
end

"Ascari and Mavroeidis (2022), equations (20a) to (20c), with ψ̄ from their equation (16) at q = 1."
function proposition_8(m, p)
    (; β, σ, κ, ϕ_π) = m.conventional
    ξ, ψ, ψ̄ = m.α_u, ϕ_π, p - (1 - p) * (1 - p * β) / (κ / σ)
    return ψ > max(1, 1 / ξ) || max(ψ̄, ψ̄ / ξ) < ψ < min(1, 1 / ξ) || ψ < min(ψ̄, ψ̄ / ξ)
end

@testset "Ascari and Mavroeidis, Proposition 8" begin
    for calibration in CALIBRATIONS, ϕ_π in RESPONSES, α_u in WEIGHTS[2:end], p in 0.05:0.1:0.95
        m = policy(calibration, ϕ_π, α_u)
        @test same_sign(m, transition_matrix(p, 1)) == proposition_8(m, p)
    end
end

@testset "Number of solutions on a grid of real rates" begin
    # Around the point where the kinks of both states meet, the number depends only on the direction.
    for calibration in CALIBRATIONS, ϕ_π in (0.5, 0.9, 1.5, 2.5), α_u in (0.3, 0.55, 0.8), p in (0.5, 0.8), q in (0.7, 0.95, 1)
        m, P = policy(calibration, ϕ_π, α_u), transition_matrix(p, q)
        centre = steady_state_rate(m.conventional) / ϕ_π
        counts = [length(msv_solutions(m, P, centre .+ 0.02 .* [cos(a), sin(a)])) for a in 0.0005:0.005:2π]
        @test all(==(1), counts) == same_sign(m, P)
    end
end

@testset "More than two states: an active rule that stays active at the bound" begin
    Random.seed!(1)
    for calibration in CALIBRATIONS, k in (3, 4, 6), α_u in (0.5, 0.8), margin in (1.02, 1.5, 4.0), _ in 1:25
        P = rand(k, k) .^ 3
        P ./= sum(P; dims = 2)
        @test same_sign(policy(calibration, margin / α_u, α_u), P)
    end
end

@testset "Closed forms, q = 1" begin
    for calibration in CALIBRATIONS, α_u in (0.0, 0.2, 0.4, 0.6), p in (0.5, 0.8)
        m = policy(calibration, 1.5, α_u)
        ρ = steady_state_rate(m.conventional)
        steady_states = msv_solutions(m, ones(1, 1), [ρ])
        @test [only(s.π) for s in steady_states] ≈ [0, bound_steady_state_inflation(m)] atol = 1e-14
    end
    @test length(msv_solutions(policy((;), 1.5, 0.7), ones(1, 1), [-log(0.99)])) == 1
    for calibration in CALIBRATIONS, α_u in 0.0:0.1:1.0, p in (0.5, 0.8), r_L in (-0.01, -0.005, 0.009)
        m = policy(calibration, 1.5, α_u)
        for s in msv_solutions(m, transition_matrix(p, 1), [r_L, steady_state_rate(m.conventional)])
            s.regimes == "(ZIR, PIR)" && @test s.π[1] ≈ trap_inflation(m, p, r_L)
        end
    end
end

@testset "Numbers quoted in the README" begin
    outcome(α_u, p, r_L) = msv_solutions(policy((;), 1.5, α_u), transition_matrix(p, 1), [r_L, -log(0.99)])
    trap(α_u, p, r_L) = only(s for s in outcome(α_u, p, r_L) if s.regimes == "(ZIR, PIR)")
    rounded(s) = round.((400s.π[1], 100s.x[1], 400s.i_n[1]); digits = 1)
    @test [length(outcome(α_u, 0.5, -0.01)) for α_u in (0.0, 0.5, 0.7, 1.0)] == [2, 2, 1, 1]
    @test [length(outcome(α_u, 0.8, -0.01)) for α_u in (0.0, 0.5, 0.7, 1.0)] == [0, 2, 1, 1]
    @test [rounded(trap(α_u, 0.5, -0.01)) for α_u in (0.0, 0.5, 0.7, 1.0)] == [(-4.1, -3.0, -2.2), (-3.5, -2.6, -1.2), (-3.4, -2.5, -1.0), (-3.2, -2.4, -0.8)]
    @test [rounded(trap(α_u, 0.8, -0.01)) for α_u in (0.5, 0.7, 1.0)] == [(-31.2, -9.5, -42.9), (-13.8, -4.2, -16.7), (-8.5, -2.6, -8.7)]
end

end

end
