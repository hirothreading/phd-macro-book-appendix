# The models that are solved with gensys of DSGE.jl, in the folder dsge/: the results saved
# there against the results that Dynare saved and against the solutions in Julia. The tests read
# the files in the results/ folders, so they need neither DSGE.jl nor Dynare.

module DsgeComparison

using CSV, DataFrames

read_dsge(model, file) =
    CSV.read(joinpath(@__DIR__, "..", "dsge", model, "results", file), DataFrame)
read_dynare(model, file) =
    CSV.read(joinpath(@__DIR__, "..", "dynare", model, "results", file), DataFrame)

"""
The largest difference between two series, relative to the largest absolute value of the
second. If the second is zero throughout, the difference is absolute.
"""
function relative_difference(series, reference)
    scale = maximum(abs, reference)
    return maximum(abs, series - reference) / (scale == 0 ? 1.0 : scale)
end

"The largest `relative_difference` over the named columns of two tables."
largest_difference(table, reference; columns = names(reference)) =
    maximum(relative_difference(table[!, column], reference[!, column]) for column in columns)

end

module TestDsgeRbc

using Test
using ..DsgeComparison: read_dsge, read_dynare, largest_difference

@testset "DSGE.jl: baseline real business cycle model" begin
    for file in ("irfs.csv", "simulation.csv", "simulation_iid_tfp.csv")
        dsge, dynare = read_dsge("rbc_baseline", file), read_dynare("rbc_baseline", file)
        @test names(dsge) == names(dynare)
        @test size(dsge) == size(dynare)
        @test largest_difference(dsge, dynare) < 1e-10
    end
end

end
