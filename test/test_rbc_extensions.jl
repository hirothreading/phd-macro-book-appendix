# The extensions of the RBC model (habits, adjustment costs, investment-specific technology): the
# impulse responses that Dynare wrote to results/ against a second solution, from the equations
# log-linearised by hand and the shared solver.

module TestRBCExtensions

using Test, BookCode, CSV, DataFrames

const α, β, δ, φ, ρ, τ = 0.36, 0.99, 0.025, 1.0, 0.95, 0.71
const YK = (1 / β - 1 + δ) / α          # steady-state output-capital ratio
const S_I = δ / YK                      # steady-state investment share
const R_K = β * α * YK                  # weight of the marginal product in the Euler equation

"""
Collect equations a·EₜWₜ₊₁ = d·Wₜ, each given as `(next, now)` with the coefficients by
name, in the matrices A₀ and D₀ for the variables `names`.
"""
function system(names, equations)
    row(coefficients) = [Float64(get(coefficients, name, 0)) for name in names]
    stack(side) = permutedims(reduce(hcat, [row(Dict(pairs(equation[side]))) for equation in equations]))
    return stack(1), stack(2)
end

"Percent responses in periods 0 to 39 to a one percent shock to `shock`, by variable."
function responses(names, equations, n_jump, n_state, shock)
    solution = solve_linear_re(system(names, equations)...; n_jump, n_state)
    states = names[n_jump+1:n_jump+n_state]
    return DataFrame(impulse_responses(solution, Float64.(states .== shock); periods = 39), names)
end

static_equations(σ, γ) = [
    ((;), (λ = 1, c = σ, c_lag = -γ * (σ - 1))),            # marginal utility
    ((;), (l = 1 + φ, λ = -1, y = -1)),                     # labour market
    ((;), (y = 1, A = -1, k = -α, l = -(1 - α))),           # production
    ((;), (y = 1, c = -(1 - S_I), i = -S_I))]               # resource constraint

"No adjustment costs: qₜ = 1/ζₜ, and consumption is the only jump variable."
function without_adjustment_costs(; σ, γ, shock)
    names = [:c, :k, :c_lag, :A, :ζ, :λ, :l, :y, :i]
    dynamic = [
        ((λ = 1, y = R_K, k = -R_K, ζ = -β * (1 - δ)), (λ = 1, ζ = -1)),     # Euler equation
        ((k = 1,), (k = 1 - δ, i = δ, ζ = δ)),
        ((c_lag = 1,), (c = 1,)),
        ((A = 1,), (A = ρ,)),
        ((ζ = 1,), (ζ = τ,))]
    return responses(names, [dynamic; static_equations(σ, γ)], 1, 4, shock)
end

"With adjustment costs, investment and Tobin's q are the jump variables."
function with_adjustment_costs(; σ, γ, κ)
    names = [:i, :q, :k, :c_lag, :i_lag, :A, :c, :λ, :l, :y]
    dynamic = [
        ((λ = 1, y = R_K, k = -R_K, q = β * (1 - δ)), (λ = 1, q = 1)),       # Euler equation
        ((i = β / (1 + β),), (i = 1, i_lag = -1 / (1 + β), q = -1 / (κ * (1 + β)))),
        ((k = 1,), (k = 1 - δ, i = δ)),
        ((c_lag = 1,), (c = 1,)),
        ((i_lag = 1,), (i = 1,)),
        ((A = 1,), (A = ρ,))]
    return responses(names, [dynamic; static_equations(σ, γ)], 2, 4, :A)
end

read_irfs(model, file) =
    CSV.read(joinpath(@__DIR__, "..", "dynare", model, "results", file), DataFrame)

"The largest absolute difference between two sets of responses, in percentage points."
difference(dynare, julia, names) =
    maximum(maximum(abs, dynare[!, name] - julia[!, name]) for name in names)

@testset "Habits and adjustment costs" begin
    names = [:c, :l, :y, :i, :k, :A]
    plain = without_adjustment_costs(σ = 4, γ = 0, shock = :A)
    habits = without_adjustment_costs(σ = 4, γ = 0.95, shock = :A)
    both = with_adjustment_costs(σ = 4, γ = 0.95, κ = 5.74)
    @test difference(read_irfs("rbc_habits", "irfs_no_habits.csv"), plain, names) < 1e-8
    @test difference(read_irfs("rbc_habits", "irfs_habits.csv"), habits, names) < 1e-8
    @test difference(read_irfs("rbc_habits", "irfs_habits_adjustment_costs.csv"), both,
                     [names; :q]) < 1e-8

    # What the chapter says: with habits consumption rises by less on impact and by more later.
    @test habits.c[1] < plain.c[1]
    @test maximum(habits.c) > maximum(plain.c)

    # Printed numbers: adjustment costs make the response of investment hump-shaped, with its peak
    # seven quarters after the shock, and hours fall on impact.
    @test round(habits.i[1]; digits = 2) == 4.53 == round(maximum(habits.i); digits = 2)
    @test round(both.i[1]; digits = 2) == 0.74
    @test round(maximum(both.i); digits = 2) == 1.91 && argmax(both.i) - 1 == 7
    @test round(both.l[1]; digits = 2) == -0.70

    # With logarithmic utility the habit terms drop out.
    @test Matrix(without_adjustment_costs(σ = 1, γ = 0.95, shock = :A)) ≈
          Matrix(without_adjustment_costs(σ = 1, γ = 0, shock = :A)) atol = 1e-10
end

@testset "Neutral and investment-specific technology" begin
    names = [:c, :l, :y, :i, :k]
    neutral = without_adjustment_costs(σ = 1, γ = 0, shock = :A)
    specific = without_adjustment_costs(σ = 1, γ = 0, shock = :ζ)
    dynare(file) = rename(read_irfs("rbc_investment_shocks", file), :zeta => :ζ)
    @test difference(dynare("irfs_neutral.csv"), neutral, [names; :A]) < 1e-8
    @test difference(dynare("irfs_investment_specific.csv"), specific, [names; :ζ]) < 1e-8

    # What the chapter says: all rise after a neutral shock. After an investment-specific
    # shock investment, hours and output rise on impact, and consumption falls.
    @test all(>(0), Vector(neutral[1, [:c, :l, :y, :i]]))
    @test all(>(0), Vector(specific[1, [:l, :y, :i]])) && specific.c[1] < 0
end

end
