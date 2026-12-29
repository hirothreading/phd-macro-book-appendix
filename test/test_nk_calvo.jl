# The New Keynesian model with Calvo pricing: the responses that Dynare computes from the nonlinear
# equations against those of the chapter's log-linear system, written for net interest rates and
# solved here with solve_linear_re, and the statements that the chapter makes about them.

module TestNkCalvo

using Test, BookCode, CSV, DataFrames

# Calibration of the chapter. Steady-state inflation is zero.
# φ is the inverse Frisch elasticity and ϕ the probability that a price cannot change. The
# elasticity of substitution drops out of the linear system.
const β, σ, φ, ϕ = 0.99, 1.0, 1.0, 0.75
const ρ_a, ρ_m, ρ_i, ϕ_π, ϕ_y = 0.95, 0.0, 0.8, 1.5, 0.0

const κ = (1 - ϕ) * (1 - ϕ * β) * (σ + φ) / ϕ        # slope of the NKPC
const ψ_ya = (1 + φ) / (σ + φ)                       # elasticity of flexible-price output

read_irfs(name) = CSV.read(joinpath(@__DIR__, "..", "dynare", "nk_calvo", "results",
                                    "$(name)_irfs.csv"), DataFrame)

# The interest rate i below is the deviation of the net rate, as in the figures. The log
# deviation of the gross rate, the chapter's î, is then βi, because R̄ = 1/β. The chapter's
# log-linear Taylor rule treats the two as equal, so its system gives slightly different numbers
# under that rule: the gap is at most 2 percent of a variable's largest response.
# In A₀EₜWₜ₊₁ = D₀Wₜ, a term on the left is dated t + 1.

"Money growth rule. W = [ŷ, π | m̂₋₁, Δln M, â | ỹ, i, m̂], shocks to Δln M and â."
function solve_money_rule()
    η = β - β / (1 - β)     # money demand: m̂ = ηi + σŷ
    A0, D0 = zeros(8, 8), zeros(8, 8)
    ŷ, π, m̂₋₁, g, â, ỹ, i, m̂ = 1:8
    A0[1, [ŷ, π]] = [1, 1 / σ];  D0[1, [ŷ, i]] = [1, β / σ]        # dynamic IS equation
    A0[2, π] = β;                D0[2, [π, ỹ]] = [1, -κ]           # NKPC
    A0[3, m̂₋₁] = 1;              D0[3, m̂] = 1
    A0[4, g] = 1;                D0[4, g] = ρ_m                    # money growth
    A0[5, â] = 1;                D0[5, â] = ρ_a                    # productivity
    D0[6, [ỹ, ŷ, â]] = [1, -1, ψ_ya]                               # output gap
    D0[7, [i, m̂, ŷ]] = [η, -1, σ]                                  # money demand
    D0[8, [m̂, m̂₋₁, g, π]] = [1, -1, -1, 1]                         # growth of real balances
    return solve_linear_re(A0, D0; n_jump = 2, n_state = 3)
end

"Taylor rule. W = [ŷ, π | u, â | ỹ, i, m̂] with u = ρ_i i₋₁ + ϵ_i, shocks to u and â."
function solve_taylor_rule()
    η = β - β / (1 - β)
    A0, D0 = zeros(7, 7), zeros(7, 7)
    ŷ, π, u, â, ỹ, i, m̂ = 1:7
    A0[1, [ŷ, π]] = [1, 1 / σ];  D0[1, [ŷ, i]] = [1, β / σ]
    A0[2, π] = β;                D0[2, [π, ỹ]] = [1, -κ]
    A0[3, u] = 1;                D0[3, i] = ρ_i
    A0[4, â] = 1;                D0[4, â] = ρ_a
    D0[5, [ỹ, ŷ, â]] = [1, -1, ψ_ya]
    D0[6, [i, u, π, ỹ]] = [-1, 1, (1 - ρ_i) * ϕ_π, (1 - ρ_i) * ϕ_y]
    D0[7, [i, m̂, ŷ]] = [η, -1, σ]
    return solve_linear_re(A0, D0; n_jump = 2, n_state = 2)
end

"The variables of the figures, from the responses of ŷ, π, â, ỹ, i and m̂ (one more period)."
function all_responses(ŷ, π, â, ỹ, i, m̂)
    r = i[1:end-1] - π[2:end] / β       # 1 + r = R/(1 + π₊₁)
    P = cumsum(π)
    return DataFrame([:A => â, :Y => ŷ, :Y_f => ψ_ya * â, :N => ŷ - â, :mc => (σ + φ) * ỹ,
                      :m => m̂, :y_gap => ỹ, :pi => π, :i => i, :r => [r; NaN], :P => P,
                      :M => m̂ + P])[1:end-1, :]
end

function money_rule_responses(shock)
    W = impulse_responses(solve_money_rule(), shock; periods = 20)
    return all_responses(eachcol(W[:, [1, 2, 5, 6, 7, 8]])...)
end

function taylor_rule_responses(shock)
    W = impulse_responses(solve_taylor_rule(), shock; periods = 20)
    return all_responses(eachcol(W[:, [1, 2, 4, 5, 6, 7]])...)
end

@testset "NK model: Dynare against the log-linear system" begin
    # Shocks in percent: 1 to productivity and money, 0.25 to the Taylor rule.
    for (name, responses) in ["money_rule_productivity" => money_rule_responses([0, 0, 1]),
                              "money_rule_monetary" => money_rule_responses([0, 1, 0]),
                              "taylor_rule_productivity" => taylor_rule_responses([0, 1]),
                              "taylor_rule_monetary" => taylor_rule_responses([0.25, 0])]
        dynare = read_irfs(name)
        for variable in names(responses)
            @test dynare[:, variable] ≈ responses[:, variable] atol = 1e-8
        end
    end
end

@testset "NK model: what the chapter says about the responses" begin
    money_a, money_m = read_irfs("money_rule_productivity"), read_irfs("money_rule_monetary")
    taylor_a, taylor_i = read_irfs("taylor_rule_productivity"), read_irfs("taylor_rule_monetary")

    # Money growth rule: the nominal rate never moves, and output mirrors the price level.
    @test all(iszero, money_a.i) && all(iszero, money_m.i)
    @test money_a.Y ≈ -money_a.P atol = 1e-8
    @test money_m.y_gap ≈ money_m.Y atol = 1e-8
    @test money_m.M ≈ ones(20) atol = 1e-8

    # Productivity shock: the Taylor rule against the money growth rule, on impact.
    @test taylor_a.Y[1] > 2 * money_a.Y[1]
    @test money_a.N[1] < taylor_a.N[1] < 0
    @test money_a.pi[1] < taylor_a.pi[1] < 0
    @test 0 < taylor_a.r[1] < money_a.r[1]
    @test all(>(0), taylor_a.M)

    # Policy shock: the real rate rises by more than the nominal rate.
    @test 0 < taylor_i.i[1] < taylor_i.r[1]
    @test taylor_i.M[1] < taylor_i.P[1] < 0 && taylor_i.Y[1] < 0
end

end
