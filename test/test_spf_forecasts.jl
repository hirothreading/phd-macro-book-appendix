# The figures of US forecasts and expectations from the Survey of Professional Forecasters: the
# dates and gaps of the series that they draw, and what happens without the survey files. These files
# and the FRED data are not in the repository, so the tests that need them are skipped without them;
# data/README.md says how to get them.

module TestSPFForecasts

using Test, Dates
using BookCode: MissingData, MissingFile

module CoreInflation
include(joinpath(@__DIR__, "..", "figures", "us_core_inflation_spf_forecast.jl"))
end

module GDPGrowth
include(joinpath(@__DIR__, "..", "figures", "us_gdp_growth_spf_forecast.jl"))
end

module LongRun
include(joinpath(@__DIR__, "..", "figures", "us_inflation_long_run_expectations.jl"))
end

const FILES = joinpath.(CoreInflation.SPF_FOLDER, ["spf_median_forecasts.csv", "first_release_growth.csv"])

# A later download adds quarters and may revise the recent ones, so the tests look at the quarters up
# to 2026Q3 and not at where the files end.
quarters(first, last) = collect(first:Month(3):last)
until(data) = filter(:date => <=(Date(2026, 7, 1)), data)

@testset "Survey of Professional Forecasters" begin
    @testset "Without the survey files" begin
        mktempdir() do empty
            @test_throws MissingFile CoreInflation.load_spf_forecasts(empty)
            @test_throws MissingFile CoreInflation.load_first_releases(empty)
        end
    end

    if !all(isfile, FILES)
        @test_skip "The survey files are not in data/spf/"
    else
        @testset "Core CPI inflation and the forecast a quarter earlier" begin
            data = until(CoreInflation.quarter_ahead_forecasts(:core_cpi_inflation_next_quarter, :core_cpi_inflation))
            @test data.date == quarters(Date(2007, 4, 1), Date(2026, 7, 1))
            @test data.date[ismissing.(data.actual)] == [Date(2025, 10, 1), Date(2026, 1, 1)]
            # The forecast of a quarter is the one of the survey of the quarter before.
            surveys = CoreInflation.load_spf_forecasts()
            survey = only(surveys.core_cpi_inflation_next_quarter[surveys.date .== Date(2019, 10, 1)])
            @test only(data.forecast[data.date .== Date(2020, 1, 1)]) == survey
            # Nothing falls outside the axis of the figure.
            @test all(x -> -2.5 < x < 9.5, [data.forecast; collect(skipmissing(data.actual))])
        end

        @testset "Real GDP growth and the forecast a quarter earlier" begin
            data = until(GDPGrowth.quarter_ahead_forecasts(:real_gdp_growth_next_quarter, :real_gdp_growth))
            filter!(:date => >=(GDPGrowth.FIRST_DATE), data)
            @test data.date == quarters(Date(2007, 4, 1), Date(2026, 7, 1))
            @test !any(ismissing, data.actual)
            # The two quarters that the figure cuts off, as its note gives them.
            outside = .!(-11 .< data.actual .< 12)
            @test data.date[outside] == [Date(2020, 4, 1), Date(2020, 7, 1)]
            @test round.(data.actual[outside]; digits = 1) == [-32.9, 33.1]
        end

        @testset "Expected inflation over ten years" begin
            try
                data = until(LongRun.long_run_expectations())
                @test data.date == quarters(Date(1991, 10, 1), Date(2026, 7, 1))
                @test data.date[ismissing.(data.inflation)] == [Date(2025, 10, 1)]
            catch exception
                exception isa MissingData || rethrow()
                @test_skip "The FRED series are not in data/fred/"
            end
        end
    end
end

end
