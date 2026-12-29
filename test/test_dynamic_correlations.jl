# The dynamic correlations of output with money, prices and interest rates, on series whose timing
# is known.

module DynamicCorrelations
include("../figures/dynamic_correlations.jl")
end

@testset "Dynamic correlations" begin
    correlations = DynamicCorrelations.dynamic_correlations
    y = [sin(t) + cos(t^2) for t in 1:60]
    at_lead(result, j) = result[findfirst(==(j), DynamicCorrelations.LEADS)]

    # x is y three quarters early, so yₜ = xₜ₋₃: x leads y, and the peak is at j = -3.
    x = [y[4:end]; 0.0; 0.0; 0.0]
    @test at_lead(correlations(y, x), -3) ≈ 1
    @test argmax(correlations(y, x)) == findfirst(==(-3), DynamicCorrelations.LEADS)

    # The other way round, x follows y.
    @test at_lead(correlations(x, y), 3) ≈ 1
    @test at_lead(correlations(y, -y), 0) ≈ -1
    @test_throws ErrorException correlations(y, y[1:end-1])
end
