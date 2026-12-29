# The Dynare versions of the growth models, of Kiyotaki and Moore (1997) and of the basic model of
# Iacoviello (2005): the numbers that Dynare wrote to results/ against the solution in Julia.
# Dynare linearises the nonlinear equations; the Julia code solves equations linearised by hand.

module DynareComparison

using CSV, DataFrames

read_results(model, file) =
    CSV.read(joinpath(@__DIR__, "..", "dynare", model, "results", file), DataFrame)

"The largest difference between two series, relative to the largest absolute value of the second."
relative_difference(dynare, julia) = maximum(abs, dynare - julia) / maximum(abs, julia)

end

module TestDynareGrowth

using Test, BookCode
using ..DynareComparison: read_results, relative_difference

# This includes the model file of the deterministic model.
include(joinpath(@__DIR__, "..", "models", "growth_stochastic", "model.jl"))

const P = GrowthParameters()

@testset "Dynare: saddle path of the deterministic growth model" begin
    (; K, C) = steady_state(P)
    solution = solve_linear_re(linearised_system(P); n_jump = 1)
    for (file, start) in ("saddle_path_from_below.csv" => 0.25, "saddle_path_from_above.csv" => 1.75)
        dynare = read_results("growth_deterministic", file)
        Ĉ, K̂ = eachcol(impulse_responses(solution, [start - 1]; periods = 40))
        @test dynare.K[1] ≈ start * K
        @test relative_difference(dynare.K, K * (1 .+ K̂)) < 1e-10
        @test relative_difference(dynare.C, C * (1 .+ Ĉ)) < 1e-10
        # The path runs along the linear policy function that the figure shows.
        @test relative_difference(dynare.C, linear_policy(P).(dynare.K)) < 1e-10
    end
end

@testset "Dynare: technology shock in the stochastic growth model" begin
    dynare = read_results("growth_stochastic", "irfs.csv")
    julia = impulse_responses(solve_stochastic_growth(P), TFP_SHOCK * 1.0; periods = 20)
    for (name, path) in zip([:C, :K, :A], eachcol(julia))
        @test relative_difference(dynare[!, name], path) < 1e-10
    end
end

end

module TestDynareKiyotakiMoore

using Test, BookCode
using ..DynareComparison: read_results, relative_difference

include(joinpath(@__DIR__, "..", "models", "kiyotaki_moore", "model.jl"))

@testset "Dynare: productivity shock in Kiyotaki and Moore" begin
    # The tolerance is looser than for the other models. Farmers owe almost the whole value of their
    # land, and Dynare has land and debt as separate states: the two terms in its decision rules
    # are thousands of times larger than their sum, so rounding leaves about 8 digits.
    dynare = read_results("kiyotaki_moore", "irfs.csv")
    irf = responses(KiyotakiMooreParameters(), PRODUCTIVITY_SHOCK)
    for (name, path) in (:k => irf.k, :k1 => irf.k′, :Y => irf.Y, :q => irf.q, :mu => irf.μ,
                         :varphi => irf.φ)
        @test relative_difference(dynare[!, name], path) < 1e-7
    end
end

end

module TestDynareIacovielloBasic

using Test, BookCode
using ..DynareComparison: read_results, relative_difference

include(joinpath(@__DIR__, "..", "models", "iacoviello_basic", "model.jl"))

@testset "Dynare: monetary policy shock in the basic model of Iacoviello" begin
    dynare = read_results("iacoviello_basic", "monetary_irfs.csv")
    irf = responses(IacovielloParameters(), POLICY_SHOCK)
    for (name, path) in (:R => irf.R, :Y => irf.Y, :pi => irf.π, :q => irf.q, :lambda => irf.λ,
                         :c => irf.c, :c1 => irf.c′, :h => irf.h, :b => irf.b, :X => irf.X,
                         :Y_cumulative => cumsum(irf.Y))
        @test relative_difference(dynare[!, name], path) < 1e-10
    end
end

end
