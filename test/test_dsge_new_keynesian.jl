# Three New Keynesian models solved with gensys of DSGE.jl: the financial accelerator, sticky
# prices and wages, and optimal policy after a cost-push shock. The results saved in the folder
# dsge/ are compared with the files that Dynare saved, which are rounded to 12 decimals, and with
# the solutions in Julia. Include test_dsge_rbc.jl first: it defines DsgeComparison.

"Compare a saved table with Dynare's file of the same name and with a solution in Julia."
module DsgeNewKeynesian

using Test
using ..DsgeComparison: read_dsge, read_dynare, largest_difference

"""
`julia` has a `column => path` pair for every column except `period`. The difference from the
Julia solution is absolute, because some responses are zero in theory and rounding error there.
"""
function test_responses(model, file, julia)
    dsge, dynare = read_dsge(model, file), read_dynare(model, file)
    @test names(dsge) == names(dynare)
    @test size(dsge) == size(dynare)
    @test dsge.period == dynare.period
    @test largest_difference(dsge, dynare) < 1e-10
    @test Set(names(dsge)) == Set(["period"; first.(julia)])
    for (column, path) in julia
        @test dsge[:, column] ≈ path atol = 1e-10 rtol = 0
    end
end

end

module TestDsgeAccelerator

using Test
import ..DsgeNewKeynesian: test_responses

include(joinpath(@__DIR__, "..", "models", "bgg_accelerator", "model.jl"))

const QUANTITIES = ["Y" => :Y, "C" => :C, "I" => :I, "G" => :G, "C_e" => :Ce, "N" => :N,
                    "Q" => :Q, "X" => :X, "K" => :K, "H" => :H, "A" => :A]
const RATES = ["r" => :r, "r_k" => :rk, "pi" => :π, "r_n" => :rn, "premium" => :premium]

@testset "DSGE.jl: financial accelerator, $file, υ = $υ" for
        (case, υ) in ["accelerator" => 0.2, "no_accelerator" => 0.0],
        (file, shock, ρa) in [("monetary_policy", :monetary_policy, 1.0),
                              ("productivity_permanent", :productivity, 1.0),
                              ("productivity_persistent", :productivity, 0.95),
                              ("government_spending", :government_spending, 1.0),
                              ("net_worth", :net_worth, 1.0)]
    irf = responses(AcceleratorParameters(; υ, ρa), shock)
    # The rates in the files are annual.
    test_responses("bgg_accelerator", "$(file)_$(case)_irfs.csv",
                   [[column => irf[name] for (column, name) in QUANTITIES];
                    [column => 4 * irf[name] for (column, name) in RATES]])
end

end

module TestDsgeStickyWages

using Test
import ..DsgeNewKeynesian: test_responses
using ..DsgeComparison: read_dsge, read_dynare

include(joinpath(@__DIR__, "..", "models", "nk_sticky_wages", "welfare.jl"))

const COLUMNS = ["y" => :y, "n" => :n, "mc" => :mc, "i" => :i, "mrs" => :mrs, "mu_w" => :μw,
                 "w" => :w, "a" => :a, "pi" => :π, "pi_w" => :πw, "mu_p" => :μp,
                 "y_gap" => :y_gap, "r" => :r]

@testset "DSGE.jl: sticky prices and wages, $file, $regime" for
        (regime, p) in zip(["both_sticky", "only_prices_sticky", "only_wages_sticky"],
                           last.(REGIMES)),
        (file, shock, size) in [("technology", :a, TECHNOLOGY_SHOCK_SD),
                                ("interest_rate", :z, INTEREST_RATE_SHOCK_SD)]
    irf = responses(p, shock, size)
    test_responses("nk_sticky_wages", "$(file)_$(regime)_irfs.csv",
                   [column => irf[name] for (column, name) in COLUMNS])
end

@testset "DSGE.jl: welfare losses" begin
    # Row by row, because the variance of the output gap is 10⁴ times larger under price
    # inflation targeting than under the other policies. A targeted variable has variance zero.
    p = StickyWageParameters()
    dsge = read_dsge("nk_sticky_wages", "welfare_losses.csv")
    dynare = read_dynare("nk_sticky_wages", "welfare_losses.csv")
    policies = ["taylor_rule" => taylor_rule,
                "price_inflation_targeting" => price_inflation_targeting,
                "wage_inflation_targeting" => wage_inflation_targeting,
                "gap_targeting" => gap_targeting]
    @test names(dsge) == names(dynare)
    @test dsge.policy == dynare.policy == first.(policies)
    for (row, reference, (_, policy)) in zip(eachrow(dsge), eachrow(dynare), policies)
        var = policy(p, TECHNOLOGY_SHOCK_SD)                    # in percent squared
        for (column, julia) in ["var_y_gap" => var.y_gap, "var_pi" => var.π, "var_pi_w" => var.πw]
            @test row[column] ≈ reference[column] rtol = 1e-9 atol = 1e-12
            @test row[column] ≈ julia rtol = 1e-9 atol = 1e-12
        end
        @test row.loss ≈ reference.loss rtol = 1e-9
        @test row.loss ≈ period_loss(p, var) / 100^2 rtol = 1e-9
    end
    @test round.(1e5 * dsge.loss; digits = 2) == [2.64, 444.62, 0.52, 0.47]   # the book's table
end

end

module TestDsgeOptimalPolicy

using Test
import ..DsgeNewKeynesian: test_responses

include(joinpath(@__DIR__, "..", "models", "nk_optimal_policy", "model.jl"))

@testset "DSGE.jl: optimal policy, $name, ρ_u = $ρ_u" for
        (name, policy) in ["discretion" => discretion, "commitment" => commitment],
        (persistence, ρ_u) in ["transitory" => 0.0, "persistent" => 0.8]
    u = ρ_u .^ (0:12)
    (; x, π, p̌) = policy(u, OptimalPolicyParameters(); ρ_u)
    test_responses("nk_optimal_policy", "$(name)_$(persistence)_irfs.csv",
                   ["x" => x, "pi" => π, "u" => u, "p" => p̌])
end

end
