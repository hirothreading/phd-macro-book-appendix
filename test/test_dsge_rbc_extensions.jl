# The extensions of the real business cycle model solved with gensys of DSGE.jl, in the folder
# dsge/: habits and investment adjustment costs, investment-specific technology, and log utility
# in leisure. The saved results against those that Dynare saved. The tests read the files in the
# results/ folders, so they need neither DSGE.jl nor Dynare. test_dsge_rbc.jl has to be loaded
# first, because it defines the module DsgeComparison.

module TestDsgeRbcHabits

using Test
using ..DsgeComparison: read_dsge, read_dynare, largest_difference

@testset "DSGE.jl: habits and investment adjustment costs" begin
    for file in ("irfs_no_habits.csv", "irfs_habits.csv", "irfs_habits_adjustment_costs.csv")
        dsge, dynare = read_dsge("rbc_habits", file), read_dynare("rbc_habits", file)
        @test names(dsge) == names(dynare)
        @test size(dsge) == size(dynare)
        @test largest_difference(dsge, dynare) < 1e-10
    end
end

end

module TestDsgeRbcInvestmentShocks

using Test
using ..DsgeComparison: read_dsge, read_dynare, largest_difference

@testset "DSGE.jl: neutral and investment-specific technology" begin
    # Each shock leaves the other technology unchanged. After the neutral shock Dynare saved
    # rounding errors of about 1e-16 for ζ, and not zeros, so a difference relative to them
    # would mean nothing: this column is compared with zero.
    for (file, unchanged) in ("irfs_neutral.csv" => "zeta", "irfs_investment_specific.csv" => "A")
        dsge = read_dsge("rbc_investment_shocks", file)
        dynare = read_dynare("rbc_investment_shocks", file)
        @test names(dsge) == names(dynare)
        @test size(dsge) == size(dynare)
        @test largest_difference(dsge, dynare; columns = setdiff(names(dynare), [unchanged])) < 1e-10
        @test maximum(abs, dsge[!, unchanged]) < 1e-14
        @test maximum(abs, dynare[!, unchanged]) < 1e-14
    end
end

end

module TestDsgeRbcLogLeisure

using Test
using ..DsgeComparison: read_dsge, read_dynare, largest_difference

@testset "DSGE.jl: moments of the model with log utility in leisure" begin
    dsge, dynare = read_dsge("rbc_log_leisure", "moments.csv"), read_dynare("rbc_log_leisure", "moments.csv")
    @test names(dsge) == names(dynare)
    @test dsge.variable == dynare.variable
    # The moments are sums over the same 512 frequencies that Dynare uses, so the two differ
    # only by rounding, and the tolerance is that of the impulse responses.
    @test largest_difference(dsge, dynare; columns = setdiff(names(dynare), ["variable"])) < 1e-10
end

end
