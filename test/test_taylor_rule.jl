# The rule of Taylor (1993) in the figures of the federal funds rate, on numbers that are easy to
# check.

module TaylorRule
include("../figures/taylor_rule.jl")
end

@testset "Taylor rule" begin
    rule = TaylorRule.taylor_rule

    # On target with no gap, the rate is the neutral real rate of 2 plus inflation of 2.
    @test rule(2, 0) == 4
    # A point of inflation raises the rate by 1.5 points, and a point of the gap by half a point.
    @test rule(3, 0) - rule(2, 0) == 1.5
    @test rule(2, 1) - rule(2, 0) == 0.5
    @test rule(1.0, -3.0) == 1.0
end
