# Government spending at the effective lower bound: the closed forms against a solution of the model's
# equations written in consumption, output and marginal cost, without the output gap or the efficient
# real rate, and against the published formulas and numbers.

module TestELBFiscalPolicy

using Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "elb_fiscal_policy", "model.jl"))

"The primitives behind a model: risk aversion, the share of spending, labour, technology, price setting."
const PRIMITIVES = [(; crra, s_g, φ, α, λ, β) for crra in (0.5, 1.0, 2.0), s_g in (0.0, 0.2),
                    (φ, α, λ, β) in ((5.0, 0.25, 0.0215, 0.99), (1.0, 0.0, 0.01, 0.97))]

function model_from(; crra, s_g, φ, α, λ, β, ϕ_y = 0.0)
    σ = crra / (1 - s_g)
    return FiscalPolicyModel(; nk = NewKeynesianModel(; β, σ, κ = λ * (σ + (φ + α) / (1 - α)), ϕ_y), φ, α)
end

"""
Consumption, output (both in deviation, as a share of steady-state output), inflation and the
interest rate in the low state, from the Euler equation, the resource constraint, marginal cost and
price setting. The normal state is absorbing and is the steady state.
"""
function low_state(; crra, s_g, φ, α, λ, β, p, r_L, g_L, at_bound, ϕ_π = 1.5)
    c, y, π, i = 1:4
    A, b = zeros(4, 4), zeros(4)
    A[1, c], A[1, i], A[1, π], b[1] = crra / (1 - s_g) * (1 - p), 1, -p, r_L
    A[2, y], A[2, c], b[2] = 1, -1, g_L
    A[3, π], A[3, c], A[3, y] = 1 - β * p, -λ * crra / (1 - s_g), -λ * (φ + α) / (1 - α)
    A[4, i] = 1
    at_bound || ((A[4, π], b[4]) = (-ϕ_π, -log(β)))
    return NamedTuple{(:c, :y, :π, :i)}(A \ b)
end

absorbing(m, p, r_L, g_L) =
    spending_solutions(m, transition_matrix(p, 1), [r_L, steady_state_rate(m.nk)], [g_L, 0])
pick(solutions, regimes) = only(s for s in solutions if s.regimes == regimes)

@testset "Government spending at the effective lower bound" begin

@testset "Levels and multipliers against the equations in consumption and marginal cost" begin
    checked = Dict("fundamentals" => 0, "confidence" => 0, "away" => 0)
    for primitives in PRIMITIVES, p in (0.3, 0.6, 0.85, 0.95)
        m = model_from(; primitives...)
        θ, threshold = slope_ratio(m.nk, p), lowest_real_rate(m.nk, p, "PIR")
        # A real rate at which the bound binds and one at which it does not, with and without spending.
        cases = [(at_bound = true, r_L = threshold + (θ > 1 ? -0.01 : 0.005), low = "ZIR"),
                 (at_bound = false, r_L = threshold + 0.005, low = "PIR")]
        for (; at_bound, r_L, low) in cases
            solve(g_L) = low_state(; primitives..., p, r_L, g_L, at_bound)
            h = 1e-4
            for g_L in (0.0, h)
                s, direct = pick(absorbing(m, p, r_L, g_L), "($low, PIR)"), solve(g_L)
                @test [s.y[1], s.π[1], s.i[1]] ≈ [direct.y, direct.π, direct.i] atol = 1e-11
                @test s.y[1] - g_L ≈ direct.c atol = 1e-11
            end
            numerical = (solve(h).y - solve(0.0).y) / h
            closed_form = at_bound ? multiplier_at_bound(m, p) : multiplier_away_from_bound(m, p)
            @test numerical ≈ closed_form rtol = 1e-7
            checked[at_bound ? (θ > 1 ? "fundamentals" : "confidence") : "away"] += 1
        end
    end
    @test all(>=(10), values(checked))
end

@testset "Efficient output and the efficient real rate" begin
    # Without price rigidity marginal cost is constant: crra/(1-s_g) (y - g) + (φ+α)/(1-α) y = 0.
    for primitives in PRIMITIVES
        m = model_from(; primitives...)
        (; crra, s_g, φ, α) = primitives
        g, y = 0.02, output(m, 0.0, 0.02)
        @test crra / (1 - s_g) * (y - g) + (φ + α) / (1 - α) * y ≈ 0 atol = 1e-15
        # The Euler equation at efficient output, with spending expected to be g′ next period.
        g′ = 0.005
        growth = output(m, 0.0, g′) - g′ - (y - g)
        @test efficient_real_rate(m, 0.01, g′ - g) ≈ 0.01 + crra / (1 - s_g) * growth
    end
end

@testset "The regime in the low state decides, not the one in the normal state" begin
    for primitives in PRIMITIVES, p in (0.4, 0.9), pir in regime_combinations(2)
        m = model_from(; primitives...)
        response = output_response(m, transition_matrix(p, 1), pir, [1.0, 0.0])
        @test response[1] ≈ (pir[1] ? multiplier_away_from_bound(m, p) : multiplier_at_bound(m, p))
        @test response[2] ≈ 0 atol = 1e-12
    end
end

@testset "Order of the multipliers, signs and limits" begin
    for primitives in PRIMITIVES
        m = model_from(; primitives...)
        ψ_yg, pole = efficient_output_response(m), persistence_threshold(m.nk)
        grid = range(0.01, 0.99; length = 99)
        for p in grid
            θ, bound, away = slope_ratio(m.nk, p), multiplier_at_bound(m, p), multiplier_away_from_bound(m, p)
            @test ψ_yg < away < 1
            @test θ > 1 ? bound > 1 : bound < ψ_yg
            @test (bound < 0) == (ψ_yg < θ < 1)
        end
        @test issorted(multiplier_at_bound.(Ref(m), filter(<(pole), grid)))
        @test issorted(multiplier_at_bound.(Ref(m), filter(>(pole), grid)))
        @test issorted(multiplier_away_from_bound.(Ref(m), grid); rev = true)
        @test multiplier_at_bound(m, pole - 1e-7) > 1e4
        @test multiplier_at_bound(m, pole + 1e-7) < -1e4
        @test multiplier_at_bound(m, 1e-9) ≈ 1 atol = 1e-6
        @test multiplier_at_bound(m, 1 - 1e-9) ≈ ψ_yg atol = 1e-6
        @test multiplier_away_from_bound(m, 1 - 1e-9) ≈ ψ_yg atol = 1e-6
    end
end

@testset "A rule with a response to the output gap" begin
    for primitives in PRIMITIVES, p in (0.4, 0.9)
        m = model_from(; primitives..., ϕ_y = 0.2)
        r_L, h = steady_state_rate(m.nk), 1e-4
        y(g_L) = pick(absorbing(m, p, r_L, g_L), "(PIR, PIR)").y[1]
        @test (y(h) - y(0.0)) / h ≈ multiplier_away_from_bound(m, p) rtol = 1e-7
    end
end

@testset "Spending at which the bound stops or starts to bind" begin
    m, p, r_L = flatter_model(), 0.9, -0.005        # θ > 1
    g = threshold_spending(m, p, r_L)
    @test 0 < g
    names(m, p, r_L, g) = [s.regimes for s in absorbing(m, p, r_L, g)]
    @test "(ZIR, PIR)" in names(m, p, r_L, 0.999g) && !("(PIR, PIR)" in names(m, p, r_L, 0.999g))
    @test "(PIR, PIR)" in names(m, p, r_L, 1.001g) && !("(ZIR, PIR)" in names(m, p, r_L, 1.001g))
    m, p, r_L = FiscalPolicyModel(), 0.8, -0.01     # θ < 1
    g = threshold_spending(m, p, r_L)
    @test isempty(names(m, p, r_L, 0.999g))
    @test names(m, p, r_L, 1.001g) == ["(PIR, PIR)", "(ZIR, PIR)"]
end

@testset "A recurring low state" begin
    for primitives in PRIMITIVES, p in (0.4, 0.9), pir in regime_combinations(2)
        m = model_from(; primitives...)
        # The absorbing case is the limit.
        near, limit = (output_response(m, transition_matrix(p, q), pir, [1.0, 0.0]) for q in (1 - 1e-9, 1))
        @test near ≈ limit rtol = 1e-5
    end
    # Against differences of two solutions.
    m, P = flatter_model(), transition_matrix(0.8, 0.98)
    r⁰, h = [-0.01, steady_state_rate(m.nk)], 1e-5
    y(g_L) = pick(spending_solutions(m, P, r⁰, [g_L, 0]), "(ZIR, PIR)").y
    @test (y(h) - y(0.0)) / h ≈ output_response(m, P, [false, true], [1.0, 0.0]) rtol = 1e-6
end

@testset "Published formulas" begin
    for primitives in PRIMITIVES, p in (0.3, 0.6, 0.95)
        m = model_from(; primitives..., ϕ_y = 0.1)
        (; β, σ, κ, ϕ_π, ϕ_y) = m.nk
        ψ_yg, s = efficient_output_response(m), 1 / σ
        # Eggertsson (2011), working paper, equation (25), and Woodford (2011), working paper, (4.7).
        ψ = 1 / (1 / s + (m.φ + m.α) / (1 - m.α))
        @test multiplier_at_bound(m, p) ≈ ((1 - p) * (1 - β * p) - p * κ * ψ) / ((1 - p) * (1 - β * p) - s * p * κ)
        # Woodford (2011), (3.16).
        ψ_w = s * (ϕ_y + κ / (1 - β * p) * (ϕ_π - p))
        @test multiplier_away_from_bound(m, p) ≈ (1 - p + ψ_w * ψ_yg) / (1 - p + ψ_w)
        # Bilbiie (2022), equation (19): the response of consumption.
        ν = 1 + s * κ / (1 - β * p)
        @test multiplier_at_bound(m, p) - 1 ≈ (1 - ψ_yg) * p * (ν - 1) / (1 - p * ν)
    end
end

@testset "Published numbers" begin
    # Eggertsson (2011), working paper, Tables 2 and 3: 2.2793 from parameters printed to four digits.
    β, ω, a, elasticity, σ = 0.9970, 1.5692, 0.7747, 12.7721, 1.1599
    κ = (1 - a) * (1 - a * β) / a * (σ + ω) / (1 + ω * elasticity)
    m = FiscalPolicyModel(; nk = NewKeynesianModel(; β, σ, κ), φ = ω, α = 0.0)
    @test multiplier_at_bound(m, 0.9030) ≈ 2.2793 atol = 0.01
end

end

end
