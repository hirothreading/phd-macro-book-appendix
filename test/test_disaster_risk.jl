# The business cycle model with disaster risk: the AK example, Propositions 1 and 2, the accuracy
# of the global solution, and the numbers that the chapter prints.

module TestDisasterRisk

using Test, BookCode, LinearAlgebra

include(joinpath(@__DIR__, "..", "models", "disaster_risk", "model.jl"))

const BENCHMARK = DisasterParameters()
const CONSTANT = DisasterParameters(sd_p = 0)
const NO_DISASTERS = DisasterParameters(p̄ = 0, sd_p = 0)

const SOLUTION = solve(BENCHMARK)
const PRICES = asset_prices(SOLUTION)
const ONLY_CAPITAL = solve(DisasterParameters(b_tfp = 0))
const ONLY_TFP = solve(DisasterParameters(b_k = 0))

"The points of the grid between 0.4 and 2.5 times the steady state."
near_steady_state(solution) =
    0.4 .< exp.(solution.grid.ln_k) ./ steady_state(solution.m).k .< 2.5

"""
The investment rate of the AK example for each disaster probability in `p`, when next period's
probability is any of them with equal chances. The Bellman equation is iterated on
(1-β)c^(1-ρ) + β(E v^(1-σ))^((1-ρ)/(1-σ)), with V = K v(p), and maximised over i by bisection
on the derivative.
"""
function ak_investment_rates(p; A, β, δ, b_k, σ, ρ)
    v = fill(A - δ, length(p))
    # The mean of (1 - x′b_k)^(1-σ) as a certainty equivalent.
    survival = (1 .- p .+ p .* (1 - b_k)^(1 - σ)) .^ (1 / (1 - σ))
    rates = zeros(length(p))
    for _ in 1:20_000
        mean_value = (sum(v .^ (1 - σ)) / length(v))^(1 / (1 - σ))
        for j in eachindex(p)
            low, high = 0.0, A
            while high - low > 1e-14
                i = (low + high) / 2
                gain = β * (survival[j] * mean_value)^(1 - ρ) * (1 - δ + i)^(-ρ) -
                       (1 - β) * (A - i)^(-ρ)
                gain > 0 ? (low = i) : (high = i)
            end
            rates[j] = (low + high) / 2
        end
        v_new = ((1 - β) .* (A .- rates) .^ (1 - ρ) .+
                 β .* (survival .* mean_value .* (1 - δ .+ rates)) .^ (1 - ρ)) .^ (1 / (1 - ρ))
        change = maximum(abs, v_new ./ v .- 1)
        v = v_new
        change < 1e-13 && return rates, v
    end
    error("The AK example did not converge.")
end

@testset "Disaster risk: the AK example" begin
    p = [0.0, 0.005, 0.02]
    A, β, δ, b_k = 0.05, 0.98, 0.02, 0.43
    rates(σ, ρ) = ak_investment_rates(p; A, β, δ, b_k, σ, ρ)

    # Power utility: investment rises with p if σ > 1 and falls if σ < 1.
    @test issorted(rates(2.0, 2.0)[1])
    @test issorted(rates(0.8, 0.8)[1]; rev = true)
    # Epstein-Zin preferences with σ > 1: only the intertemporal elasticity gives the sign, and
    # risk aversion gives the size.
    @test issorted(rates(4.0, 1.5)[1])
    @test issorted(rates(4.0, 0.8)[1]; rev = true)
    range_of_rates(σ) = rates(σ, 0.8)[1][1] - rates(σ, 0.8)[1][end]
    @test range_of_rates(4.0) > range_of_rates(2.0) > 0

    # The first-order condition of the chapter, with g = v^(1-ρ).
    σ, ρ = 4.0, 0.8
    i, v = rates(σ, ρ)
    g = v .^ (1 - ρ)
    @test ((A .- i) ./ (1 - δ .+ i)) .^ (-ρ) ≈
          β / (1 - β) .* (1 .- p .+ p .* (1 - b_k)^(1 - σ)) .^ ((1 - ρ) / (1 - σ)) .*
          (sum(g .^ ((1 - σ) / (1 - ρ))) / 3)^((1 - ρ) / (1 - σ)) rtol = 1e-9
end

@testset "Disaster risk: Propositions 1 and 2" begin
    # The discount factors that the chapter prints.
    @test BENCHMARK.β == 0.993
    @test round(equivalent_discount_factor(CONSTANT); digits = 4) == 0.9924

    # Proposition 1: the same quantities as without disasters and with β*.
    β_star = equivalent_discount_factor(CONSTANT)
    with = solve(CONSTANT)
    without = solve(DisasterParameters(p̄ = 0, sd_p = 0, β = β_star))
    hours(solution, k) = cubic_spline(solution.grid.ln_k, solution.N[:, 1])(log(k))
    # Below the kink where investment becomes zero, at about 1.75 times the steady state.
    for k in steady_state(CONSTANT).k .* (0.5:0.25:1.5)
        @test hours(with, k) ≈ hours(without, k) rtol = 1e-6
    end
    # The return on equity in a disaster is (1-b_k) times the return in normal times.
    prices = asset_prices(with)
    shocks(disaster) = (; ε = zeros(3), disaster = [false, false, disaster], p = fill(CONSTANT.p̄, 3))
    gross(disaster) = 1 + path(with, prices; shocks(disaster)...).equity[3] / 100
    @test gross(true) ≈ (1 - CONSTANT.b_k) * gross(false) rtol = 1e-7

    # β* < β if and only if ρ < 1.
    @test equivalent_discount_factor(DisasterParameters(ρ = 0.5)) < 0.993
    @test equivalent_discount_factor(DisasterParameters(ρ = 1.0)) ≈ 0.993
    @test equivalent_discount_factor(DisasterParameters(ρ = 1.5)) > 0.993

    # Proposition 2: the solution also solves the Bellman equation of a model in which disasters
    # do no damage and the discount factor is β*(p).
    (; m, grid, v, N, c, ln_κ) = SOLUTION
    harmless = DisasterParameters(b_k = 0, b_tfp = 0)
    β_star = equivalent_discount_factor.(Ref(m), grid.p)
    ce = certainty_equivalent(harmless, grid, v, ln_κ)
    bellman = (utility.(Ref(m), c, N) .^ (1 - m.ρ) .+ β_star' .* ce .^ (1 - m.ρ)) .^ (1 / (1 - m.ρ))
    @test bellman ≈ v rtol = 1e-7
end

@testset "Disaster risk: accuracy of the global solution" begin
    # The price of equity solves its recursion, and it is the capital stock while investment is
    # positive. The two are computed in different ways.
    interior = near_steady_state(SOLUTION) .&& SOLUTION.i .> 1e-6
    @test maximum(abs, (log.(PRICES.equity).-SOLUTION.ln_κ)[interior]) < 1e-5
    @test minimum(SOLUTION.i) > -1e-12

    # The same if disasters destroy only capital or only TFP, when k = K/z jumps in a disaster.
    # Here the error comes from the ends of the grid.
    for (solution, bound) in ((ONLY_CAPITAL, 1e-5), (ONLY_TFP, 5e-3))
        positive = near_steady_state(solution) .&& solution.i .> 1e-6
        errors = log.(asset_prices(solution).equity) .- solution.ln_κ
        @test maximum(abs, errors[positive]) < bound
    end

    # Between the points of the grid, the policy satisfies the Euler equation E[M R] = 1.
    (; m, grid) = SOLUTION
    ln_k = grid.ln_k[1:end-1] .+ step(grid.ln_k) / 2
    at_midpoints(X) = reduce(hcat, [exp.(cubic_spline(grid.ln_k, log.(x)).(ln_k)) for x in eachcol(X)])
    k, N, v = exp.(ln_k), at_midpoints(SOLUTION.N), at_midpoints(SOLUTION.v)
    c, i = consumption.(Ref(m), k, N), investment.(Ref(m), k, N)
    fine = (; m, grid = Grid(ln_k, grid.p, grid.Q, grid.ε, grid.weight), v, N, c, i,
              ln_κ = log.((1 - m.δ) .* k .+ i))
    # Tobin's q is 1 while investment is positive and lower when it is zero.
    q = at_midpoints(PRICES.equity ./ exp.(SOLUTION.ln_κ))
    investment_return = m.α .* output.(Ref(m), k, N) ./ k .+ (1 - m.δ) .* q
    euler = price(fine, investment_return, 0; in_disaster = 1 - m.b_k) .- 1
    positive = near_steady_state(fine) .&& i .> 0.01
    @test maximum(abs, euler[positive]) < 2e-4
    @test maximum(abs, euler[positive.&&k.<steady_state(m).k]) < 1e-5
end

@testset "Disaster risk: the linearised model" begin
    # Without disasters, the responses to a TFP shock are close to those of the linearised model.
    m = NO_DISASTERS
    steady = steady_state(m)
    "Hours at which the labour supply condition gives consumption c."
    function hours(k, c)
        low, high = 1e-6, 1 - 1e-6
        for _ in 1:60
            N = (low + high) / 2
            consumption(m, k, N) > c ? (low = N) : (high = N)
        end
        return (low + high) / 2
    end
    function equations((c′, k′, c, k))
        N′, N = hours(k′, c′), hours(k, c)
        R′ = 1 - m.δ + m.α * output(m, k′, N′) / k′
        growth = exp(m.μ * (m.υ * (1 - m.ρ) - 1))
        return [log(k′ * exp(m.μ) / ((1 - m.δ) * k + output(m, k, N) - c)),
                log(m.β * growth * R′ * marginal_utility(m, c′, N′) / marginal_utility(m, c, N))]
    end
    h, levels = 1e-5, [steady.c, steady.k, steady.c, steady.k]
    J = reduce(hcat, (equations(levels .* exp.(h * e)) - equations(levels .* exp.(-h * e))) / 2h
                     for e in eachcol(I(4)))
    linear = solve_linear_re(-J[:, 1:2] \ J[:, 3:4]; n_jump = 1)

    # A rise of z by γ lowers k = K/z by γ.
    ln_k = -m.γ * linear.eigenvalues[1] .^ (0:24)
    irf = responses(m, :tfp)
    @test 100 * (ln_k .+ m.γ) ≈ irf.K[QUARTERS.>=0] atol = 0.02
    @test 100 * (only(linear.Φ) * ln_k .+ m.γ) ≈ irf.C[QUARTERS.>=0] atol = 0.02
end

@testset "Disaster risk: numbers in the chapter" begin
    on_impact(irf, name) = irf[name][findfirst(==(0), QUARTERS)]
    before(irf, name) = irf[name][1]
    rounded(x) = round(x; digits = 2)

    # A TFP shock: nearly the same quantities, different returns.
    irfs = responses.((solve(NO_DISASTERS), solve(CONSTANT), SOLUTION), :tfp)
    @test rounded.(on_impact.(irfs, :I)) == (2.37, 2.41, 2.40)
    @test rounded.(on_impact.(irfs, :Y)) == (0.91, 0.91, 0.91)
    @test rounded.(before.(irfs, :risk_free)) == (0.91, 0.23, 0.21)
    @test rounded.(before.(irfs, :equity)) == (0.91, 0.97, 0.95)
    @test rounded.(before.(irfs, :levered)) == (0.93, 1.55, 2.07)

    # A disaster with b_k = b_tfp moves the economy to another growth path at once.
    disaster = responses(SOLUTION, :disaster)
    for name in (:Y, :C, :I, :K)
        @test disaster[name][QUARTERS.>=0] ≈ fill(-43, 25) atol = 1e-4
    end
    @test maximum(abs, disaster.N) < 1e-4

    # Disasters that destroy only capital or only TFP.
    @test round(on_impact(responses(ONLY_CAPITAL, :disaster), :I)) == 59
    @test round(on_impact(responses(ONLY_TFP, :disaster), :I)) == -97

    # A doubling of the disaster probability.
    irf = responses(SOLUTION, :probability)
    @test rounded(on_impact(irf, :p)) == 100
    @test rounded.((on_impact(irf, :I), on_impact(irf, :Y), on_impact(irf, :C), on_impact(irf, :N))) ==
          (-3.94, -0.56, 0.62, -0.85)
    after = findfirst(==(1), QUARTERS)
    @test rounded.((irf.risk_free[after], irf.government_bond[after], irf.equity[after])) ==
          (-0.56, 0.03, 0.94)
    @test rounded(on_impact(irf, :levered)) == -13.29

    # If disasters destroy only TFP, capital rises, whatever the intertemporal elasticity.
    for solution in (ONLY_TFP, solve(DisasterParameters(b_k = 0, ρ = 2)))
        @test responses(solution, :probability).K[end] > 0
    end
end

end
