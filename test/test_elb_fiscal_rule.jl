# Government spending that follows a rule at the effective lower bound: the closed forms and the
# number of solutions against a search over all regimes in a system written in consumption, output,
# marginal cost and spending, without the output gap or the efficient real rate.

module TestELBFiscalRule

using Test, LinearAlgebra, Random

include(joinpath(@__DIR__, "..", "models", "elb_fiscal_policy", "fiscal_rule.jl"))

"The primitives behind a model: risk aversion, the share of spending, labour, technology, price setting."
const PRIMITIVES = [(; crra, s_g, φ, α, λ, β) for crra in (0.5, 1.0, 2.0), s_g in (0.0, 0.3),
                    (φ, α, λ, β) in ((5.0, 0.25, 0.0215, 0.99), (1.0, 0.0, 0.01, 0.97))]

function policy_from(; crra, s_g, φ, α, λ, β, ϕ_π = 1.5)
    σ = crra / (1 - s_g)
    return FiscalPolicyModel(; nk = NewKeynesianModel(; β, σ, κ = λ * (σ + (φ + α) / (1 - α)), ϕ_π), φ, α)
end

"The growth rule for which ϕ_g has a given value."
growth_model(policy, ϕ_g) = SpendingRuleModel(; policy, rule = GrowthRule(required_response(policy, ϕ_g)))

"""
All solutions by brute force. Inflation and the interest rate depend on the state only. Consumption
and output (as shares of steady-state output) may also depend on the level of spending g, with the
same slope in both states: c = c[j] + slope_c g, y = y[j] + slope_y g. The slopes follow from a real
marginal cost that does not depend on g and from y = c + g. The unknowns are c, y, π and i in each state.
"""
function brute_force(; crra, s_g, φ, α, λ, β, ϕ_π = 1.5, ψ_π, level = false, P, r⁰)
    ρ, risk, labour = -log(β), crra / (1 - s_g), (φ + α) / (1 - α)
    slope_c = -labour / (risk + labour)
    solutions = NamedTuple[]
    for slack in ((true, true), (false, true), (true, false), (false, false))
        A, b = zeros(8, 8), zeros(8)
        c, y, π, i = (j -> j), (j -> 2 + j), (j -> 4 + j), (j -> 6 + j)
        for j in 1:2
            # Euler equation: risk (E c′ - c) = i - E π′ - r⁰, with E g′ - g known from the rule.
            A[j, i(j)], b[j] = 1, r⁰[j]
            A[j, c(j)] += risk
            for k in 1:2
                A[j, c(k)] -= risk * P[j, k]
                A[j, π(k)] -= P[j, k]
            end
            if level
                A[2+j, π(j)] = -ψ_π                         # y - c = g = ψ_π π
            else
                A[j, π(j)] -= risk * slope_c * ψ_π          # g′ - g = ψ_π π
            end
            A[2+j, y(j)], A[2+j, c(j)] = 1, -1              # resource constraint, net of g
            # Price setting: π = β E π′ + λ (risk c + labour y).
            A[4+j, π(j)] += 1
            for k in 1:2
                A[4+j, π(k)] -= β * P[j, k]
            end
            A[4+j, c(j)], A[4+j, y(j)] = -λ * risk, -λ * labour
            A[6+j, i(j)] = 1
            slack[j] && ((A[6+j, π(j)], b[6+j]) = (-ϕ_π, ρ))
        end
        z = A \ b
        asked = ρ .+ ϕ_π .* z[5:6]
        all((asked .>= 0) .== slack) || continue
        push!(solutions, (; slack, c = z[1:2], y = z[3:4], π = z[5:6], i = z[7:8]))
    end
    return solutions
end

count_solutions(m, P, r⁰) = length(msv_solutions(m, P, r⁰))

@testset "Spending rules at the effective lower bound" begin

@testset "All solutions against brute force in consumption and marginal cost" begin
    rng = Xoshiro(1)
    found = zeros(Int, 5)
    for primitives in PRIMITIVES, level in (false, true), draw in 1:60
        policy = policy_from(; primitives...)
        ψ_π = required_response(policy, 3 * rand(rng) - 1)
        P = transition_matrix(0.05 + 0.9 * rand(rng), draw % 3 == 0 ? 1.0 : 0.05 + 0.9 * rand(rng))
        ρ = steady_state_rate(policy.nk)
        r⁰ = [ρ - 0.03 * rand(rng), draw % 2 == 0 ? ρ : ρ + 0.02 * (rand(rng) - 0.5)]
        m = SpendingRuleModel(; policy, rule = level ? LevelRule(ψ_π) : GrowthRule(ψ_π))
        ours, direct = msv_solutions(m, P, r⁰), brute_force(; primitives..., ψ_π, level, P, r⁰)
        @test length(ours) == length(direct)
        for (s, d) in zip(ours, direct)
            @test s.π ≈ d.π atol = 1e-8
            @test s.i ≈ d.i atol = 1e-8
            g = level ? ψ_π .* s.π : zeros(2)
            @test output.(Ref(policy), s.x, g) ≈ d.y atol = 1e-7
        end
        found[length(ours)+1] += 1
    end
    @test found[1] > 0 && found[2] > 0 && found[3] > 0      # no solution, one, and two all occur
end

@testset "One solution for every real rate if and only if ϕ_g > 1" begin
    for primitives in PRIMITIVES, ϕ_π in (1.05, 1.5, 3.0), p in (0.1, 0.5, 0.8, 0.99), q in (0.1, 0.6, 0.95, 1.0)
        policy, P = policy_from(; primitives..., ϕ_π), transition_matrix(p, q)
        for ϕ_g in (1.001, 1.3, 5.0)
            @test same_sign(growth_model(policy, ϕ_g), P)
        end
        for ϕ_g in (-0.4, -0.04, 0.0, 0.2, 0.7, 0.999)
            ϕ_π + ϕ_g > 1 && @test !same_sign(growth_model(policy, ϕ_g), P)
        end
        # The determinants in closed form, with the response of i - rᵉ to inflation in each state.
        λ, ϕ_g = p + q - 1, 0.4
        persistence = passive_rule_bound(policy.nk, λ)
        ϖ_L, ϖ_H = (1 - q) / (2 - p - q), (1 - p) / (2 - p - q)
        for (pir, determinant) in zip(regime_combinations(2), regime_determinants(growth_model(policy, ϕ_g), P))
            a_L, a_H = ϕ_g .+ ϕ_π .* pir
            @test determinant ≈ ϖ_L * (a_L - 1) * (a_H - persistence) + ϖ_H * (a_L - persistence) * (a_H - 1) atol = 1e-9
        end
    end
end

@testset "The number of solutions for given real rates" begin
    rng = Xoshiro(2)
    for primitives in PRIMITIVES, draw in 1:100
        policy = policy_from(; primitives...)
        P = transition_matrix(0.02 + 0.97 * rand(rng), draw % 2 == 0 ? 1.0 : 0.02 + 0.97 * rand(rng))
        @test count_solutions(growth_model(policy, 1.01 + 2 * rand(rng)), P, 0.2 .* (rand(rng, 2) .- 0.5)) == 1
    end
    # An absorbing normal state with r⁰ = ρ in it: four, two or none; two; one.
    for primitives in PRIMITIVES, p in (0.3, 0.6, 0.9, 0.97), ϕ_g in (-0.3, 0.0, 0.3, 0.8, 1.2)
        policy = policy_from(; primitives...)
        m, P, ρ = growth_model(policy, ϕ_g), transition_matrix(p, 1), steady_state_rate(policy.nk)
        low, high = lowest_real_rate(m, p, "PIR"), lowest_real_rate(m, p, "ZIR")
        counts = [count_solutions(m, P, [r, ρ]) for r in ρ .- range(1e-6, 0.08; length = 97)]
        if ϕ_g > 1
            @test all(==(1), counts)
        elseif ϕ_g > persistence_with_sticky_prices(policy, p)
            @test all(==(2), counts)
        else
            @test low < high < ρ
            @test count_solutions(m, P, [(high + ρ) / 2, ρ]) == 4
            @test count_solutions(m, P, [(low + high) / 2, ρ]) == 2
            @test count_solutions(m, P, [low - 0.001, ρ]) == 0
        end
    end
end

@testset "Closed forms with an absorbing normal state" begin
    for primitives in PRIMITIVES, p in (0.3, 0.8, 0.95), ϕ_g in (0.0, 0.3, 0.8, 1.2, 2.0), r_L in (0.005, -0.005, -0.05)
        policy = policy_from(; primitives...)
        m, ρ = growth_model(policy, ϕ_g), steady_state_rate(policy.nk)
        @test efficient_rate_response(m) ≈ ϕ_g
        for s in msv_solutions(m, transition_matrix(p, 1), [r_L, ρ])
            low, normal = s.regimes[2:4], s.regimes[7:9]
            @test s.π[1] ≈ low_state_inflation(m, p, r_L, low, normal) atol = 1e-10
            @test s.π[2] ≈ normal_state_inflation(m, normal) atol = 1e-10
        end
        if ϕ_g > 1
            s = only(msv_solutions(m, transition_matrix(p, 1), [r_L, ρ]))
            @test (s.i[1] == 0) == (r_L < lowest_real_rate(m, p, "PIR"))
        end
    end
end

@testset "The published condition" begin
    # Murakami, Shchapov and Zhang (2026), accepted manuscript, equation (22): Γψ > 1 with Γ = s_g σ φ/(s_c φ + σ), where
    # spending is in log deviations, σ is risk aversion, and output is linear in labour.
    for crra in (0.5, 1.0, 3.0), s_g in (0.1, 0.3), φ in (0.5, 2.0), ψ in (0.4, 2.5)
        policy = policy_from(; crra, s_g, φ, α = 0.0, λ = 0.08, β = 0.99)
        Γ = s_g * crra * φ / ((1 - s_g) * φ + crra)
        @test efficient_rate_response(SpendingRuleModel(; policy, rule = GrowthRule(s_g * ψ))) ≈ Γ * ψ
    end
end

@testset "A simulated path with spending as a state variable" begin
    # The equations hold in every period whatever the level of spending at the start.
    primitives = (crra = 2.0, s_g = 0.2, φ = 5.0, α = 0.25, λ = 0.01, β = 0.99)
    policy, p = policy_from(; primitives...), 0.85
    m, ρ, r_L = growth_model(policy, 1.2), steady_state_rate(policy.nk), -0.04
    s = only(msv_solutions(m, transition_matrix(p, 1), [r_L, ρ]))
    @test s.i[1] == 0
    risk, labour = primitives.crra / (1 - primitives.s_g), (primitives.φ + primitives.α) / (1 - primitives.α)
    for g₀ in (0.0, -0.05, 0.03)
        π = [fill(s.π[1], 6); zeros(3)]
        g = spending_path(m.rule, π; g₀)
        y(state, g) = output(policy, s.x[state], g)
        for t in 1:6                       # the low state in t; both states are possible in t+1
            c = y(1, g[t]) - g[t]
            expected_c = p * y(1, g[t+1]) + (1 - p) * y(2, g[t+1]) - g[t+1]
            @test risk * (expected_c - c) ≈ s.i[1] - p * s.π[1] - r_L atol = 1e-12
            @test s.π[1] ≈ primitives.β * p * s.π[1] + primitives.λ * (risk * c + labour * y(1, g[t])) atol = 1e-12
        end
        @test g[1] == g₀                    # spending does not move on impact
        @test all(<(0), diff(g[1:7]))       # it falls while the low state lasts
        @test g[7] == g[8] == g[9]          # and stays at its new level afterwards
    end
end

@testset "A rule for the level of spending" begin
    for primitives in PRIMITIVES, p in (0.3, 0.8, 0.95), q in (0.6, 1.0), ϕ in (-20.0, -2.0, 0.0, 2.0, 20.0)
        policy = policy_from(; primitives...)
        m, P = SpendingRuleModel(; policy, rule = LevelRule(required_response(policy, ϕ))), transition_matrix(p, q)
        ρ = steady_state_rate(policy.nk)
        @test !same_sign(m, P)
        # Without a shock both steady states are solutions, whatever the response.
        inflation = [s.π for s in msv_solutions(m, P, [ρ, ρ])]
        @test any(π -> isapprox(π, [0, 0]; atol = 1e-10), inflation)
        @test any(π -> isapprox(π, [-ρ, -ρ]; atol = 1e-10), inflation)
        # No solution if the real rate is low enough on average.
        q < 1 && @test count_solutions(m, P, fill(ρ / policy.nk.ϕ_π - 0.001, 2)) == 0
    end
end

end

end
