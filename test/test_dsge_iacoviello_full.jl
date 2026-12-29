# The extended model of Iacoviello (2005), solved with gensys of DSGE.jl from the equations
# log-linearised by hand, against the responses that Dynare computes from the nonlinear equations.
# test_dsge_rbc.jl, which defines DsgeComparison, must be loaded first.

module TestDsgeIacovielloFull

using Test
using ..DsgeComparison: read_dsge, read_dynare, largest_difference

@testset "DSGE.jl: Iacoviello's extended model" begin
    for file in ("monetary_irfs.csv", "productivity_irfs.csv", "housing_irfs.csv")
        dsge, dynare = read_dsge("iacoviello_full", file), read_dynare("iacoviello_full", file)
        @test names(dsge) == names(dynare)
        @test size(dsge) == size(dynare)
        # The Dynare file is rounded to 10 decimals, so no number can be compared more closely than
        # 5e-11. Relative to the largest response of a column, that is more than 1e-9 where the
        # response is small: R after the housing preference shock, and K after the productivity shock.
        @test maximum(abs, Matrix(dsge) - Matrix(dynare)) < 1e-9
        @test largest_difference(dsge, dynare) < 2e-9
    end
end

end
