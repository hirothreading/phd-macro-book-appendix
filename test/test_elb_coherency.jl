# Existence and number of solutions at the effective lower bound: the closed forms against the
# search over regimes, and both against the published results of Ascari and Mavroeidis (2022). They
# write σ for our 1/σ, λ for κ, ψ for ϕ_π and μ for ρ. Their real rate shock r^L is realised one
# period later than ours, so that our r_L is ρ + p r^L.

module TestELBCoherency

using Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "elb_coherency", "model.jl"))

const REGIMES = ["(PIR, PIR)", "(ZIR, PIR)", "(PIR, ZIR)", "(ZIR, ZIR)"]
const PROBABILITIES = 0.03:0.07:0.96
nk_models(ϕ_π) = [NewKeynesianModel(; ϕ_π), NewKeynesianModel(; ϕ_π, σ = 2.5, κ = 0.3),
                  NewKeynesianModel(; ϕ_π, σ = 0.4, κ = 0.05, β = 0.97)]
all_models(ϕ_π) = [FisherianModel(; ϕ_π); FisherianModel(; ϕ_π, β = 0.97); nk_models(ϕ_π)]

"The solutions with an absorbing normal state in which r = ρ."
absorbing_solutions(m, p, r_L) = msv_solutions(m, transition_matrix(p, 1), [r_L, steady_state_rate(m)])

"The largest error in the model's equations, written out period by period, over the states."
function largest_error(m::NewKeynesianModel, P, r, s)
    (; β, σ, κ, ϕ_π, ϕ_y) = m
    errors = map(eachindex(r)) do j
        Eπ, Ex = sum(P[j, l] * s.π[l] for l in eachindex(r)), sum(P[j, l] * s.x[l] for l in eachindex(r))
        max(abs(s.x[j] - Ex + (s.i[j] - Eπ - r[j]) / σ), abs(s.π[j] - β * Eπ - κ * s.x[j]),
            abs(s.i[j] - max(0, -log(β) + ϕ_π * s.π[j] + ϕ_y * s.x[j])))
    end
    return maximum(errors)
end

function largest_error(m::FisherianModel, P, r, s)
    errors = map(eachindex(r)) do j
        max(abs(s.i[j] - r[j] - sum(P[j, l] * s.π[l] for l in eachindex(r))),
            abs(s.i[j] - max(0, -log(m.β) + m.ϕ_π * s.π[j])))
    end
    return maximum(errors)
end

@testset "Coherency at the effective lower bound" begin

@testset "Every solution found satisfies the equations of the model" begin
    models = [all_models(1.5); all_models(0.6); NewKeynesianModel(; σ = 2, ϕ_π = 1.2, ϕ_y = 0.3)]
    for m in models, p in (0.3, 0.8), q in (0.6, 0.9, 1), r_L in (-0.01, 0.004, 0.009)
        P, r = transition_matrix(p, q), [r_L, steady_state_rate(m)]
        for s in msv_solutions(m, P, r)
            @test largest_error(m, P, r, s) < 1e-12
        end
    end
end

@testset "Fisherian model with an absorbing state: solutions and thresholds" begin
    for β in (0.99, 0.97), ϕ_π in (1.1, 1.5, 3.0), p in (0.2, 0.5, 0.8, 0.95)
        m = FisherianModel(; β, ϕ_π)
        ρ = -log(β)
        first_pair, second_pair = ρ * p / ϕ_π, ρ * (1 - p + p / ϕ_π)
        @test lowest_real_rate(m, p, "PIR") ≈ first_pair
        @test lowest_real_rate(m, p, "ZIR") ≈ second_pair
        @test 0 < first_pair < second_pair < ρ
        h = 1e-3 * (second_pair - first_pair)
        names(r_L) = [s.regimes for s in absorbing_solutions(m, p, r_L)]
        @test names(ρ) == names(second_pair + h) == REGIMES
        @test names(second_pair - h) == names(first_pair + h) == REGIMES[1:2]
        @test names(first_pair - h) == names(-1.0) == []
        # The four solutions of the search against the closed forms.
        r_L = (second_pair + ρ) / 2
        solutions = absorbing_solutions(m, p, r_L)
        @test [s.π[1] for s in solutions] ≈ [(r_L - ρ) / (ϕ_π - p), -r_L / p,
                                             (r_L - ρ - (1 - p) * ρ) / (ϕ_π - p), (-r_L + (1 - p) * ρ) / p]
        @test [s.π[2] for s in solutions] ≈ [0, 0, -ρ, -ρ] atol = 1e-14
        @test all(iszero, solutions[1].x)
    end
end

@testset "Ascari and Mavroeidis, Table 2" begin
    ψ, μ, p = 1.5, 0.01, 0.7
    m = FisherianModel(; β = exp(-μ), ϕ_π = ψ)
    table_2(shock) = [p * shock / (ψ - p), -shock - μ / p, (p * shock - (1 - p) * μ) / (ψ - p), -shock - μ]
    first_bound, second_bound = μ * (ψ - p) / (ψ * p), μ * (ψ - 1) / ψ    # on -r^L
    inflation(shock) = [s.π[1] for s in absorbing_solutions(m, p, μ + p * shock)]
    @test inflation(-0.99 * second_bound) ≈ table_2(-0.99 * second_bound)
    @test inflation(-1.01 * second_bound) ≈ table_2(-1.01 * second_bound)[1:2]
    @test inflation(-0.99 * first_bound) ≈ table_2(-0.99 * first_bound)[1:2]
    @test isempty(inflation(-1.01 * first_bound))
end

@testset "Closed forms against the search, q = 1" begin
    for m in [all_models(1.5); all_models(1.05)], p in (0.1, 0.4, 0.6, 0.7, 0.9)
        ρ, θ = steady_state_rate(m), slope_ratio(m, p)
        for r_L in range(-0.03, ρ; length = 23), s in absorbing_solutions(m, p, r_L)
            low, normal = s.regimes[2:4], s.regimes[7:9]
            @test s.π[1] ≈ low_state_inflation(m, p, r_L, low, normal) atol = 1e-12
            @test s.π[2] ≈ normal_state_inflation(m, normal) atol = 1e-12
            m isa NewKeynesianModel || continue
            @test s.x[1] ≈ low_state_output_gap(m, p, s.π[1], normal) atol = 1e-10
        end
        # The number of solutions on both sides of each threshold.
        for (normal, other) in (("PIR", "ZIR"), ("ZIR", "PIR"))
            threshold = lowest_real_rate(m, p, normal)
            names(r_L) = [s.regimes for s in absorbing_solutions(m, p, r_L) if s.regimes[7:9] == normal]
            above, below = names(threshold + 1e-6), names(threshold - 1e-6)
            @test above == (θ < 1 ? ["(PIR, $normal)", "(ZIR, $normal)"] : ["(PIR, $normal)"])
            @test below == (θ < 1 ? [] : ["(ZIR, $normal)"])
        end
        if θ < 1
            @test 0 < lowest_real_rate(m, p, "PIR") < lowest_real_rate(m, p, "ZIR") < ρ
        else
            @test lowest_real_rate(m, p, "PIR") < 0 && lowest_real_rate(m, p, "ZIR") > ρ
            # Exactly two solutions for every r_L up to ρ, one for each regime after the shock.
            @test all(r_L -> length(absorbing_solutions(m, p, r_L)) == 2, range(-0.5, ρ; length = 101))
        end
    end
end

@testset "Passive rules, q = 1: one solution, or two and none" begin
    for ϕ_π in (0.3, 0.6, 0.9), m in all_models(ϕ_π), p in (0.2, 0.5, 0.7, 0.95)
        b, threshold = p * (1 - slope_ratio(m, p)), lowest_real_rate(m, p, "PIR")
        @test b ≈ passive_rule_bound(m, p)
        counts = [length(absorbing_solutions(m, p, threshold + h)) for h in (-0.05, -1e-6, 1e-6)]
        @test counts == (0 < b < ϕ_π ? [0, 0, 2] : [1, 1, 1])
    end
end

@testset "Ascari and Mavroeidis, Proposition 5" begin
    for m in all_models(1.5), p in (0.3, 0.6, 0.72, 0.9)
        θ, μ, ψ = slope_ratio(m, p), steady_state_rate(m), m.ϕ_π
        if θ > 1
            @test !isempty(absorbing_solutions(m, p, μ - p * 5.0))
        else
            bound = μ * ((ψ - p) / (ψ * p) + θ / ψ)     # the largest -r^L with a solution, (11b)
            @test μ - p * bound ≈ lowest_real_rate(m, p, "PIR")
            @test length(absorbing_solutions(m, p, μ - p * bound * (1 - 1e-4))) >= 2
            @test isempty(absorbing_solutions(m, p, μ - p * bound * (1 + 1e-4)))
        end
    end
end

@testset "θ > 1 is the existence condition D > 0 of the literature" begin
    for m in nk_models(1.5)
        (; β, σ, κ) = m
        D(p) = (1 - p) * (1 - β * p) - p * κ / σ
        @test all(p -> (D(p) > 0) == (slope_ratio(m, p) > 1), 0.01:0.01:0.99)
        threshold = persistence_threshold(m)
        @test 0 < threshold < 1
        @test abs(D(threshold)) < 1e-12
        @test slope_ratio(m, threshold) ≈ 1
        @test slope_ratio(m, threshold - 0.01) > 1 > slope_ratio(m, threshold + 0.01)
        for p in (0.2, 0.9), r_L in (-0.01, 0.005)
            π_L = low_state_inflation(m, p, r_L, "ZIR", "PIR")
            @test π_L ≈ κ * r_L / (σ * D(p))
            @test low_state_output_gap(m, p, π_L, "PIR") ≈ (1 - β * p) * r_L / (σ * D(p))
        end
    end
end

@testset "Demand and supply in the low state" begin
    for m in nk_models(1.5), p in (0.5, 0.8), r_L in (-0.01, 0.0075)
        for s in absorbing_solutions(m, p, r_L)
            s.regimes[7:9] == "PIR" || continue
            @test demand(m, p, r_L, s.π[1]) ≈ s.x[1] atol = 1e-10
            @test supply(m, p, s.π[1]) ≈ s.x[1] atol = 1e-10
        end
        # θ is the slope of demand at the bound relative to that of supply, with π on the vertical axis.
        low = -2 * steady_state_rate(m) / m.ϕ_π
        slope(curve) = 1e-3 / (curve(low + 1e-3) - curve(low))
        @test slope(π -> demand(m, p, r_L, π)) / slope(π -> supply(m, p, π)) ≈ slope_ratio(m, p)
    end
end

"The determinant of the system in inflation and the output gap of both states, neither eliminated."
function full_determinant(m, P, pir)
    R = Diagonal(pir)
    phillips = [(I-m.β*P) (-m.κ*Matrix(I, 2, 2))]
    is_curve = [(m.ϕ_π*R-P) (m.σ*(I-P)+m.ϕ_y*R)]
    return det([phillips; is_curve])
end

@testset "Determinants" begin
    for ϕ_π in (0.0, 0.3, 0.8, 1.2, 1.5, 4.0), p in PROBABILITIES, q in (0.05:0.1:0.95..., 1)
        P = transition_matrix(p, q)
        # Printed in Ascari and Mavroeidis (2022, p. 6).
        @test regime_determinants(FisherianModel(; ϕ_π), P) ≈
              [(ϕ_π - 1) * (1 - p - q + ϕ_π), p * (1 - ϕ_π) + q - 1, p - 1 + q * (1 - ϕ_π), p + q - 1] atol = 1e-12
        # The New Keynesian determinants through the bound on a passive rule.
        w = (1 - q) / (2 - p - q)       # share of time in the low state
        for m in nk_models(ϕ_π)
            b = passive_rule_bound(m, p + q - 1)
            determinants = regime_determinants(m, P)
            @test determinants ≈ [(ϕ_π - 1) * (ϕ_π - b), b - ϕ_π * (b * (1 - w) + w),
                                  b - ϕ_π * (b * w + 1 - w), b] atol = 1e-9
            full = [full_determinant(m, P, pir) for pir in regime_combinations(2)]
            @test full ≈ m.κ^2 * determinants atol = 1e-9
        end
    end
end

"Ascari and Mavroeidis's ψ_{p,q,β,σλ}, equation (16), with their σ equal to 1/σ here."
function equation_16(m, p, q)
    β, σλ = m.β, m.κ / m.σ
    return p + q - 1 - (2 - p - q) * (1 - p * β - q * β + β) / σλ
end

@testset "Same-sign condition: Ascari and Mavroeidis, Proposition 7" begin
    grid = [(p, q) for p in PROBABILITIES for q in (0.02:0.07:0.93..., 1)]
    for ϕ_π in (1.01, 1.5, 3.0, 20.0), m in all_models(ϕ_π)
        @test !any(((p, q),) -> same_sign(m, transition_matrix(p, q)), grid)
    end
    for ϕ_π in (0.05, 0.5, 0.95), m in nk_models(ϕ_π)
        for (p, q) in grid
            b = equation_16(m, p, q)
            @test b ≈ passive_rule_bound(m, p + q - 1)
            @test same_sign(m, transition_matrix(p, q)) == (b < 0 || ϕ_π < b)
        end
    end
    # Fisherian model with an absorbing state: ϕ_π < p (p. 14).
    for ϕ_π in (0.2, 0.5, 0.9), p in PROBABILITIES
        @test same_sign(FisherianModel(; ϕ_π), transition_matrix(p, 1)) == (ϕ_π < p)
    end
    # One example of each case of the proposition.
    @test equation_16(NewKeynesianModel(; ϕ_π = 0.9), 0.5, 1) < 0
    @test same_sign(NewKeynesianModel(; ϕ_π = 0.9), transition_matrix(0.5, 1))
    @test same_sign(NewKeynesianModel(; ϕ_π = 0.5), transition_matrix(0.8, 1))
    @test !same_sign(NewKeynesianModel(; ϕ_π = 0.6), transition_matrix(0.8, 1))
end

@testset "Ascari and Mavroeidis, Table 1: the calibrations with a bound below one" begin
    # σ is one in both, so their σλ is κ.
    @test round(passive_rule_bound(NewKeynesianModel(; κ = 0.4479), 0.7); digits = 3) == 0.494
    @test round(passive_rule_bound(NewKeynesianModel(; κ = 0.2), 0.8); digits = 3) == 0.592
    # The others have a bound of one: the condition is ϕ_π < 1.
    for (β, σ, λ, p) in [(0.99, 1, 0.4479, 0.4), (0.99, 1, 0.02, 0.8), (0.9969, 0.6868, 0.0091, 0.9035),
                         (0.997, 0.6202, 0.0079, 0.86)]
        @test passive_rule_bound(NewKeynesianModel(; β, σ = 1 / σ, κ = λ), p) < 0
    end
end

@testset "A rule that also responds to the output gap" begin
    for m in nk_models(1.0), ϕ_π in (0.2, 0.7, 0.98, 1.2), ϕ_y in (0.05, 0.5, 2.0), p in PROBABILITIES, q in (0.3, 0.77, 1)
        rule = NewKeynesianModel(; m.β, m.σ, m.κ, ϕ_π, ϕ_y)
        λ = p + q - 1
        b = passive_rule_bound(m, λ)
        long_run, transitory = ϕ_π + (1 - m.β) * ϕ_y / m.κ, ϕ_π + (1 - m.β * λ) * ϕ_y / m.κ
        @test same_sign(rule, transition_matrix(p, q)) == (long_run < 1 && (b < 0 || transitory < b))
    end
end

@testset "What the same-sign condition means for the number of solutions" begin
    # Real rates in every direction from the point (ρ/ϕ_π, ρ/ϕ_π), where the kinks of both states meet.
    # The number of solutions depends only on the direction. No ϕ_π here equals p+q-1, where the
    # determinant of (PIR, PIR) is zero in the Fisherian model.
    for ϕ_π in (0.3, 0.6, 1.5), m in all_models(ϕ_π), p in (0.15, 0.5, 0.8, 0.93), q in (0.35, 0.72, 0.9, 1)
        P, centre = transition_matrix(p, q), steady_state_rate(m) / ϕ_π
        counts = [length(msv_solutions(m, P, centre .+ 0.01 .* [cos(a), sin(a)])) for a in 0.0005:0.001:2π]
        if same_sign(m, P)
            @test all(==(1), counts)
        else
            @test any(!=(1), counts)
        end
    end
    # With r = ρ in the normal state the solution can be unique for every r_L tried although the
    # condition fails: the theorem is about every value of r in both states.
    m, P = NewKeynesianModel(; σ = 2.0, ϕ_π = 0.5), transition_matrix(0.96, 0.8)
    @test !same_sign(m, P)
    @test all(r_L -> length(msv_solutions(m, P, [r_L, steady_state_rate(m)])) == 1, range(-0.05, 0.01; length = 200))
    # The condition can also fail with a solution for every pair of real rates, and several for
    # some: the example in the chapter's footnote, on a grid from -10 to 10 percent a quarter.
    m, P = FisherianModel(; ϕ_π = 0.75), transition_matrix(0.8, 0.9)
    @test regime_determinants(m, P) ≈ [-0.0125, 0.1, 0.025, 0.7]
    @test !same_sign(m, P)
    counts = [length(msv_solutions(m, P, [r_L, r_H])) for r_L in -0.1:0.001:0.1, r_H in -0.1:0.001:0.1]
    @test sort(unique(counts)) == [1, 3]
    # The determinant of (ZIR, ZIR) is zero when p + q = 1. The search leaves that combination out.
    @test !same_sign(FisherianModel(), transition_matrix(0.4, 0.6))
    # By hand: both rates are positive in (PIR, PIR), and in (PIR, ZIR) the rate of the low state is -0.002.
    found = msv_solutions(FisherianModel(), transition_matrix(0.4, 0.6), [0.008, 0.01])
    @test [s.regimes for s in found] == ["(PIR, PIR)", "(ZIR, PIR)"]
end

@testset "Two cases that the condition θ > 1 or a unique solution can hide" begin
    # θ > 1 does not give existence for every r_L when the normal state is not absorbing.
    m = NewKeynesianModel()
    @test slope_ratio(m, 0.5) > 1
    solutions(q, r_L) = msv_solutions(m, transition_matrix(0.5, q), [r_L, steady_state_rate(m)])
    @test length(solutions(0.95, -0.010)) == 2
    @test isempty(solutions(0.95, -0.012))
    @test length(solutions(1, -0.012)) == 2
    # With ϕ_π below a positive bound, the unique solution has inflation rise when the real rate falls.
    s = only(absorbing_solutions(NewKeynesianModel(; ϕ_π = 0.5), 0.8, 0.005))
    @test s.regimes == "(PIR, PIR)" && s.π[1] > 0
end

"Rouwenhorst's three-state approximation of an autoregression with persistence ρ."
function rouwenhorst_3(ρ, standard_deviation)
    a = (1 + ρ) / 2
    P = [a^2 2a*(1-a) (1-a)^2; a*(1-a) a^2+(1-a)^2 a*(1-a); (1-a)^2 2a*(1-a) a^2]
    return P, sqrt(2 / (1 - ρ^2)) * standard_deviation * [-1, 0, 1]
end

@testset "Up to 2ᵏ solutions with k states" begin
    # Ascari and Mavroeidis (2022, p. 14 and Figure 7): 8 solutions with three states.
    μ = 2 * log(1.005)
    P, M = rouwenhorst_3(0.9, 0.0007)
    m = FisherianModel(; β = exp(-μ), ϕ_π = 1.5)
    solutions = msv_solutions(m, P, μ .- P * M)
    @test length(solutions) == 8
    @test allunique(s.regimes for s in solutions)
    # One state, no shock: the two steady states.
    @test [only(s.π) for s in msv_solutions(m, ones(1, 1), [μ])] ≈ [0, -μ] atol = 1e-14
end

@testset "Baseline numbers quoted in the README" begin
    m, annual = NewKeynesianModel(), 400
    @test round(persistence_threshold(m); digits = 3) == 0.665
    @test round.(slope_ratio.(Ref(m), [0.5, 0.8]); digits = 2) == [2.94, 0.3]
    @test round(annual * lowest_real_rate(m, 0.5, "PIR"); digits = 1) == -2.6
    @test round(annual * lowest_real_rate(m, 0.8, "PIR"); digits = 1) == 1.5
end

end

end
