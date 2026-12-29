# The file of Laubach-Williams estimates is complete, and has the properties that the chapter on
# the New Keynesian model describes. The other series of the chapter's data figures are not in the
# repository, so nothing here reads them.

module LaubachWilliams
include("../figures/laubach_williams.jl")
end

@testset "Laubach-Williams estimates" begin
    estimates = LaubachWilliams.load_laubach_williams()

    @testset "Every quarter from 1961Q1 to 2026Q3, without gaps" begin
        Date, Month = LaubachWilliams.Date, LaubachWilliams.Month
        @test estimates.date == Date(1961, 1, 1):Month(3):Date(2026, 7, 1)
        @test !any(ismissing, Matrix(estimates))
    end

    # In the last quarter there are no later data, so filter and smoother agree.
    @testset "One-sided and two-sided estimates end at the same value" begin
        for variable in ("rstar", "trend_growth", "output_gap")
            @test estimates[end, variable * "_one_sided"] ≈ estimates[end, variable * "_two_sided"]
        end
    end
end
