# Optimal policy with distortionary taxes and debt: the closed form satisfies the constraints and
# agrees with a direct solution of the first-order conditions, and the numbers that the chapter prints.

module TestTaxesDebt

using Test, LinearAlgebra

printed_as(computed, printed; digits) = round(computed; digits) == printed

include(joinpath(@__DIR__, "..", "models", "nk_taxes_debt", "model.jl"))

"""
Solve the first-order conditions and constraints for periods 0 to T-1 as one linear system. The unknowns
of a period are x, π, tax, debt, ξ (multiplier on the Phillips curve) and ζ (on the budget constraint).
All variables are constant after the last period.
"""
function stacked_solution(p, T; f)
    (; β, σ, κ) = p
    (; ϑ, ψ, b_y, b_τ) = coefficients(p)
    A, r = zeros(6T, 6T), zeros(6T)
    at(t, i) = 6min(t, T - 1) + i
    for t in 0:T-1
        row(i) = 6t + i
        add!(i, s, j, value) = s >= 0 && (A[row(i), at(s, j)] += value)
        add!(1, t, 1, ϑ); add!(1, t, 5, -κ); add!(1, t, 6, -(1-β) * b_y - σ); add!(1, t-1, 6, σ)
        add!(2, t, 2, 1); add!(2, t, 5, 1); add!(2, t-1, 5, -1); add!(2, t, 6, -1); add!(2, t-1, 6, 1)
        add!(3, t, 5, κ * ψ); add!(3, t, 6, (1-β) * b_τ)
        t < T-1 ? (add!(4, t, 6, 1); add!(4, t+1, 6, -1)) : (add!(4, t, 4, 1); add!(4, t-1, 4, -1))
        add!(5, t, 2, 1); add!(5, t+1, 2, -β); add!(5, t, 1, -κ); add!(5, t, 3, -κ * ψ)
        add!(6, t-1, 4, 1); add!(6, t, 2, -1); add!(6, t, 1, -σ - (1-β) * b_y); add!(6, t, 3, -(1-β) * b_τ)
        add!(6, t, 4, -β); add!(6, t+1, 2, β); add!(6, t+1, 1, β * σ)
        t == 0 && (r[row(6)] = -f)
    end
    z = reshape(A \ r, 6, T)
    return (; x = z[1, :], π = z[2, :], tax = z[3, :], debt = z[4, :])
end

@testset "Taxes and debt: closed form against the stacked first-order conditions" for p in
        (TaxesDebtParameters(), TaxesDebtParameters(σ = 1.2, ω = 1.0, κ = 0.05, τ = 0.3, debt = 0.8))
    closed, stacked = fiscal_stress(p; periods = 59, f = 10.0), stacked_solution(p, 60; f = 10.0)
    for name in keys(closed)
        @test closed[name] ≈ stacked[name] atol = 1e-8
    end
end

@testset "Taxes and debt: numbers in the chapter" begin
    p = TaxesDebtParameters()
    (; x, π, tax, debt) = fiscal_stress(p; periods = 12, f = 10.0)
    @test printed_as(π[1], 0.13; digits = 2)
    @test all(iszero, π[2:end])
    @test printed_as(x[1], 0.15; digits = 2)
    @test printed_as(x[2], -0.69; digits = 2)
    @test printed_as(p.τ * tax[1], 2.60; digits = 2)
    @test printed_as(p.τ * tax[2], 0.35; digits = 2)
    @test printed_as(debt[1], 8.73; digits = 2)
    @test 10.0 * p.debt ≈ 6.0                    # the shock, in percent of annual output
end

end
