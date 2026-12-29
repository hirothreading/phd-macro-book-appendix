# The growth models, Kiyotaki and Moore (1997) and the basic model of Iacoviello (2005) solved with
# gensys of DSGE.jl: the results saved in dsge/ against the results that Dynare saved and against
# the solutions in Julia. Needs DsgeComparison from test_dsge_rbc.jl.

module TestDsgeGrowth

using Test, BookCode
using ..DsgeComparison: read_dsge, read_dynare, largest_difference, relative_difference

# This includes the model file of the deterministic model.
include(joinpath(@__DIR__, "..", "models", "growth_stochastic", "model.jl"))

const P = GrowthParameters()

@testset "DSGE.jl: saddle path of the deterministic growth model" begin
    (; K, C) = steady_state(P)
    solution = solve_linear_re(linearised_system(P); n_jump = 1)
    for (file, start) in ("saddle_path_from_below.csv" => 0.25, "saddle_path_from_above.csv" => 1.75)
        dsge, dynare = read_dsge("growth_deterministic", file), read_dynare("growth_deterministic", file)
        @test names(dsge) == names(dynare)
        @test size(dsge) == size(dynare)
        @test largest_difference(dsge, dynare) < 1e-10
        Ĉ, K̂ = eachcol(impulse_responses(solution, [start - 1]; periods = 40))
        @test relative_difference(dsge.K, K * (1 .+ K̂)) < 1e-10
        @test relative_difference(dsge.C, C * (1 .+ Ĉ)) < 1e-10
    end
end

@testset "DSGE.jl: technology shock in the stochastic growth model" begin
    dsge, dynare = read_dsge("growth_stochastic", "irfs.csv"), read_dynare("growth_stochastic", "irfs.csv")
    @test names(dsge) == names(dynare)
    @test size(dsge) == size(dynare)
    @test largest_difference(dsge, dynare) < 1e-10
    julia = impulse_responses(solve_stochastic_growth(P), TFP_SHOCK * 1.0; periods = 20)
    for (name, path) in zip([:C, :K, :A], eachcol(julia))
        @test relative_difference(dsge[!, name], path) < 1e-10
    end
end

end

module TestDsgeKiyotakiMoore

using Test, BookCode
using ..DsgeComparison: read_dsge, read_dynare, largest_difference, relative_difference

include(joinpath(@__DIR__, "..", "models", "kiyotaki_moore", "model.jl"))

@testset "DSGE.jl: productivity shock in Kiyotaki and Moore" begin
    dsge, dynare = read_dsge("kiyotaki_moore", "irfs.csv"), read_dynare("kiyotaki_moore", "irfs.csv")
    @test names(dsge) == names(dynare)
    @test size(dsge) == size(dynare)
    # Looser than for the other models. Farmers owe almost the whole value of their land, and
    # Dynare's decision rules have two terms in past land and past debt that are thousands of
    # times larger than their sum, so its result has about 8 digits.
    @test largest_difference(dsge, dynare) < 1e-7
    # The solutions in gensys and in Julia have net worth as their only state and agree closely.
    irf = responses(KiyotakiMooreParameters(), PRODUCTIVITY_SHOCK)
    for (name, path) in (:k => irf.k, :k1 => irf.k′, :Y => irf.Y, :q => irf.q, :mu => irf.μ,
                         :varphi => irf.φ)
        @test relative_difference(dsge[!, name], path) < 1e-11
    end
end

end

module TestDsgeIacovielloBasic

using Test, BookCode
using ..DsgeComparison: read_dsge, read_dynare, largest_difference, relative_difference

include(joinpath(@__DIR__, "..", "models", "iacoviello_basic", "model.jl"))

@testset "DSGE.jl: monetary policy shock in the basic model of Iacoviello" begin
    dsge = read_dsge("iacoviello_basic", "monetary_irfs.csv")
    dynare = read_dynare("iacoviello_basic", "monetary_irfs.csv")
    @test names(dsge) == names(dynare)
    @test size(dsge) == size(dynare)
    @test largest_difference(dsge, dynare) < 1e-10
    irf = responses(IacovielloParameters(), POLICY_SHOCK)
    for (name, path) in (:R => irf.R, :Y => irf.Y, :pi => irf.π, :q => irf.q, :lambda => irf.λ,
                         :c => irf.c, :c1 => irf.c′, :h => irf.h, :b => irf.b, :X => irf.X,
                         :Y_cumulative => cumsum(irf.Y))
        @test relative_difference(dsge[!, name], path) < 1e-10
    end
end

end
