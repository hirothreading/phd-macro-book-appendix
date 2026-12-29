# The Dynare versions of three models that the book solves in Julia: optimal policy after a
# cost-push shock, the financial accelerator, and sticky prices and wages. Every column of the CSV
# files that Dynare wrote is compared with the Julia solution. The files are rounded to 12
# decimals, so the two should agree to about 1e-12.

"Compare the columns of Dynare's files with Julia's solutions."
module DynareFiles

using Test, CSV, DataFrames

read_results(model, file) =
    CSV.read(joinpath(@__DIR__, "..", "dynare", model, "results", file), DataFrame)

"""
`expected` has a `column => path` pair for every column of `file` except `period`. Period 0 is
the first element of each path.
"""
function test_columns(model, file, expected; atol = 1e-10)
    irfs = read_results(model, file)
    @test irfs.period == 0:nrow(irfs)-1
    @test Set(names(irfs)) == Set(["period"; first.(expected)])
    for (column, path) in expected
        @test length(path) == nrow(irfs)
        @test irfs[:, column] ≈ path atol = atol rtol = 0
    end
end

end

module TestDynareOptimalPolicy

using Test
import ..DynareFiles: test_columns

include(joinpath(@__DIR__, "..", "models", "nk_optimal_policy", "model.jl"))

@testset "Dynare: optimal policy, $name, ρ_u = $ρ_u" for
        (name, policy) in ["discretion" => discretion, "commitment" => commitment],
        (persistence, ρ_u) in ["transitory" => 0.0, "persistent" => 0.8]
    u = ρ_u .^ (0:12)
    (; x, π, p̌) = policy(u, OptimalPolicyParameters(); ρ_u)
    test_columns("nk_optimal_policy", "$(name)_$(persistence)_irfs.csv",
                 ["x" => x, "pi" => π, "u" => u, "p" => p̌])
end

end

module TestDynareAccelerator

using Test
import ..DynareFiles: test_columns

include(joinpath(@__DIR__, "..", "models", "bgg_accelerator", "model.jl"))

const QUANTITIES = ["Y" => :Y, "C" => :C, "I" => :I, "G" => :G, "C_e" => :Ce, "N" => :N,
                    "Q" => :Q, "X" => :X, "K" => :K, "H" => :H, "A" => :A]
const RATES = ["r" => :r, "r_k" => :rk, "pi" => :π, "r_n" => :rn, "premium" => :premium]

@testset "Dynare: financial accelerator, $file, υ = $υ" for
        (case, υ) in ["accelerator" => 0.2, "no_accelerator" => 0.0],
        (file, shock, ρa) in [("monetary_policy", :monetary_policy, 1.0),
                              ("productivity_permanent", :productivity, 1.0),
                              ("productivity_persistent", :productivity, 0.95),
                              ("government_spending", :government_spending, 1.0),
                              ("net_worth", :net_worth, 1.0)]
    irf = responses(AcceleratorParameters(; υ, ρa), shock)
    # The rates in the files are annual.
    test_columns("bgg_accelerator", "$(file)_$(case)_irfs.csv",
                 [[column => irf[name] for (column, name) in QUANTITIES];
                  [column => 4 * irf[name] for (column, name) in RATES]])
end

end

module TestDynareStickyWages

using Test
import ..DynareFiles: test_columns, read_results

include(joinpath(@__DIR__, "..", "models", "nk_sticky_wages", "welfare.jl"))

const COLUMNS = ["y" => :y, "n" => :n, "mc" => :mc, "i" => :i, "mrs" => :mrs, "mu_w" => :μw,
                 "w" => :w, "a" => :a, "pi" => :π, "pi_w" => :πw, "mu_p" => :μp,
                 "y_gap" => :y_gap, "r" => :r]

@testset "Dynare: sticky prices and wages, $file, $regime" for
        (regime, p) in zip(["both_sticky", "only_prices_sticky", "only_wages_sticky"],
                           last.(REGIMES)),
        (file, shock, size) in [("technology", :a, TECHNOLOGY_SHOCK_SD),
                                ("interest_rate", :z, INTEREST_RATE_SHOCK_SD)]
    irf = responses(p, shock, size)
    test_columns("nk_sticky_wages", "$(file)_$(regime)_irfs.csv",
                 [column => irf[name] for (column, name) in COLUMNS])
end

@testset "Dynare: welfare losses" begin
    p = StickyWageParameters()
    losses = read_results("nk_sticky_wages", "welfare_losses.csv")
    policies = ["taylor_rule" => taylor_rule,
                "price_inflation_targeting" => price_inflation_targeting,
                "wage_inflation_targeting" => wage_inflation_targeting,
                "gap_targeting" => gap_targeting]
    @test losses.policy == first.(policies)
    for (row, (_, policy)) in zip(eachrow(losses), policies)
        var = policy(p, TECHNOLOGY_SHOCK_SD)                    # in percent squared
        @test row.var_y_gap ≈ var.y_gap rtol = 1e-9 atol = 1e-12
        @test row.var_pi ≈ var.π rtol = 1e-9 atol = 1e-12
        @test row.var_pi_w ≈ var.πw rtol = 1e-9 atol = 1e-12
        @test row.loss ≈ period_loss(p, var) / 100^2 rtol = 1e-9
    end
    @test round.(1e5 * losses.loss; digits = 2) == [2.64, 444.62, 0.52, 0.47]   # the book's table
end

end
