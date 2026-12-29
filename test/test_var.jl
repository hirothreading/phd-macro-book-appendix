# The code for vector autoregressions, on series whose properties are known. The short code in
# svar.jl is also compared with VARToolbox.jl, which computes the impulse responses of the figures:
# on the same series, and on the data of the figures if they have been downloaded.

using BookCode: MissingSeries

module SVAR
include("../models/var/autocorrelations.jl")
end

module Toolbox
include("../models/var/var.jl")
end

module StockWatson
include("../models/var_monetary_policy/stock_watson.jl")
end

module ChristianoEichenbaumEvans
include("../models/var_monetary_policy/christiano_eichenbaum_evans.jl")
end

module Gali
include("../models/var_technology_shocks/gali.jl")
end

"""
Test that svar.jl and VARToolbox.jl agree on the estimates and on C under both restrictions.
The absolute tolerances are `atol_coefficients` for the coefficients, `atol_long_run` for C under
the long-run restriction, which depends on them, and 1e-10 for Σ and C under the short-run
restriction.
"""
function test_agreement(data, lags; atol_coefficients = 1e-10, atol_long_run = 1e-10)
    var = SVAR.estimate_var(data; lags)
    toolbox, _ = Toolbox.VARmodel(data, lags)
    @test [var.c reduce(hcat, var.B)] ≈ toolbox.F rtol = 0 atol = atol_coefficients
    @test var.Σ ≈ toolbox.sigma rtol = 0 atol = 1e-10
    @test SVAR.recursive_identification(var) ≈
          Toolbox.responses(toolbox, "short"; periods = 0)[1, :, :] rtol = 0 atol = 1e-10
    @test SVAR.long_run_identification(var) ≈
          Toolbox.responses(toolbox, "long"; periods = 0)[1, :, :] rtol = 0 atol = atol_long_run
end

"The data that `load` returns, or `nothing` if a FRED series has not been downloaded."
function data_if_downloaded(load)
    try
        return load()
    catch exception
        exception isa MissingSeries || rethrow()
        return nothing
    end
end

@testset "Vector autoregressions" begin
    V = SVAR
    B₁, B₂ = [0.5 0.1; -0.2 0.6], [0.2 0.0; 0.1 -0.1]
    C = [1.0 0.0; 0.5 2.0]

    # 20,000 observations of Zₜ = c + B₁Zₜ₋₁ + B₂Zₜ₋₂ + Cεₜ.
    ε = randn(Toolbox.Xoshiro(1), 20_000, 2)
    data = zeros(size(ε))
    for t in 3:size(data, 1)
        data[t, :] = [1, -1] + B₁ * data[t-1, :] + B₂ * data[t-2, :] + C * ε[t, :]
    end
    var = V.estimate_var(data; lags = 2)

    @testset "Least squares recovers the coefficients" begin
        @test var.c ≈ [1, -1] atol = 0.1
        @test var.B[1] ≈ B₁ atol = 0.05
        @test var.B[2] ≈ B₂ atol = 0.05
        @test var.Σ ≈ C * C' rtol = 0.05
    end

    @testset "A variable can have fewer lags than another" begin
        short = V.estimate_var(data; lags = [2, 1])
        @test iszero(short.B[2][:, 2])
        @test !iszero(short.B[2][:, 1])
    end

    @testset "Recursive identification" begin
        estimate = V.recursive_identification(var)
        @test estimate * estimate' ≈ var.Σ
        @test estimate[1, 2] == 0
        @test estimate ≈ C atol = 0.1
    end

    @testset "Long-run identification" begin
        impact = V.long_run_identification(var)
        long_run = (V.I - sum(var.B)) \ impact
        @test impact * impact' ≈ var.Σ
        @test long_run[1, 2] ≈ 0 atol = 1e-8
        @test long_run[1, 1] > 0 && long_run[2, 2] > 0
    end

    @testset "svar.jl and VARToolbox.jl agree" begin
        @testset "Simulated data" begin
            test_agreement(data, 2)
        end

        # The regressors of the last two VARs are levels of trending series, and nearly collinear:
        # the condition number of the matrix of regressors is about a million. The two algorithms for
        # least squares then differ more in the coefficients, but not in Σ.
        tight = (;)
        loose = (; atol_coefficients = 1e-5, atol_long_run = 1e-7)
        stock_watson = StockWatson.stock_watson_data
        cee = ChristianoEichenbaumEvans.cee_data
        samples = [
            ("Stock and Watson", tight,
             () -> stock_watson((:inflation, :unemployment, :funds_rate))),
            ("Stock and Watson, interest rate first", tight,
             () -> stock_watson((:funds_rate, :unemployment, :inflation))),
            ("Galí", tight, Gali.gali_data),
            ("Christiano, Eichenbaum and Evans, M1", loose, () -> cee("M1SL")),
            ("Christiano, Eichenbaum and Evans, M2", loose, () -> cee("M2SL"))]
        @testset "$name" for (name, tolerances, load) in samples
            sample = data_if_downloaded(load)
            if isnothing(sample)
                @test_skip "The FRED series are not in data/fred/"
            else
                test_agreement(sample, 4; tolerances...)
            end
        end
    end

    @testset "With one lag the responses are BⁿC, as in the chapter" begin
        one_lag = V.estimate_var(data; lags = 1)
        toolbox, _ = Toolbox.VARmodel(data, 1)
        for (name, identify) in ("short" => V.recursive_identification,
                                 "long" => V.long_run_identification)
            irfs = Toolbox.responses(toolbox, name; periods = 6)
            @test all(irfs[n+1, :, :] ≈ one_lag.B[1]^n * identify(one_lag) for n in 0:6)
        end
    end

    @testset "Autocorrelations" begin
        correlations = V.autocorrelations(var; max_lag = 3)
        @test correlations[1, 1, 1] ≈ 1
        @test correlations[1, 1, 2] ≈ correlations[1, 2, 1]
        # Variable 1 with variable 2 two periods earlier, in the simulated data.
        x, y = data[3:end, 1], data[1:end-2, 2]
        x, y = x .- sum(x) / length(x), y .- sum(y) / length(y)
        @test correlations[3, 1, 2] ≈ x'y / sqrt(x'x * y'y) atol = 0.03

        # A first-order autoregression with coefficient ρ has the autocorrelations ρᵏ.
        ar1 = V.VAR([0.0], [fill(0.9, 1, 1)], ones(1, 1), zeros(1, 1), zeros(1, 1), [1])
        @test V.autocorrelations(ar1; max_lag = 5)[:, 1, 1] ≈ 0.9 .^ (0:5)
    end

    @testset "Bands" begin
        draws = reshape(collect(500.0:-1:1), 1, 500)
        @test Toolbox.percentile_band(draws) == (; lower = [12.0], upper = [489.0])
        band = Toolbox.standard_error_band([10.0], [1.0 2.0 3.0]; width = 2)
        @test band.lower ≈ [8.0] && band.upper ≈ [12.0]

        sample, _ = Toolbox.VARmodel(data[1:200, :], 2)
        bootstrap() = Toolbox.bootstrap_responses(sample, "short"; periods = 4, draws = 20)
        @test bootstrap() == bootstrap()        # the seed makes the draws reproducible
        @test all(iszero, bootstrap()[1, 1, 2, :])
    end

    # Output is productivity times hours, and levels are cumulated growth rates.
    @testset "Levels in the VAR of Galí" begin
        growth = reshape([1.0 0.5; 0.2 -0.1], 2, 2, 1)
        @test Gali.level_responses(growth)[:, :, 1] ≈ [1.0 1.5 0.5; 1.2 1.6 0.4]
    end
end
