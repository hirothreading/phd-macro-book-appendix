# The New Keynesian models solved with gensys of DSGE.jl, in dsge/nk_calvo/ and
# dsge/nk_determinacy/. The Calvo model is compared with what Dynare computes from its nonlinear
# equations, and the determinacy region with the eigenvalues and the boundary of the Julia model.

module TestDsgeNkCalvo

using Test
using ..DsgeComparison: read_dsge, read_dynare, largest_difference

@testset "DSGE.jl: New Keynesian model with Calvo pricing" begin
    for rule in ("money_rule", "taylor_rule"), shock in ("productivity", "monetary")
        file = "$(rule)_$(shock)_irfs.csv"
        dsge, dynare = read_dsge("nk_calvo", file), read_dynare("nk_calvo", file)
        @test names(dsge) == names(dynare)
        @test size(dsge) == size(dynare)
        # Dynare's files are rounded to ten decimals.
        @test largest_difference(dsge, dynare) < 1e-9
    end
end

end

module TestDsgeNkDeterminacy

using Test, BookCode, LinearAlgebra
using ..DsgeComparison: read_dsge

include(joinpath(@__DIR__, "..", "models", "nk_determinacy", "model.jl"))

@testset "DSGE.jl: determinacy region of the New Keynesian model" begin
    p = DeterminacyParameters()
    region = read_dsge("nk_determinacy", "determinacy_region.csv")
    # 21 values of ϕ_y, each with 200 values of ϕ_π and two next to the boundary
    @test size(region) == (21 * 202, 4)
    for row in eachrow(region)
        # Xₜ = A EₜXₜ₊₁ has two jump variables, so the eigenvalues of A⁻¹ decide.
        verdict = determinacy(1 ./ eigvals(system_matrix(row.ϕ_π, row.ϕ_y, p)), 2)
        @test row.exists == (verdict != :no_solution)
        @test (row.exists && row.unique) == (verdict == :unique)
        @test row.unique == (row.ϕ_π > smallest_inflation_response(row.ϕ_y, p))
    end
end

end
