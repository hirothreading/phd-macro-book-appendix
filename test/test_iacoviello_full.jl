# The extended model of Iacoviello (2005): the steady state and the responses that Dynare computes
# from the nonlinear equations against the equations log-linearised by hand and solved with
# solve_linear_re, and the statements that the chapter makes about the responses.

module TestIacovielloFull

using Test, BookCode, CSV, DataFrames

# Calibration of the chapter. A digit counts the primes of the chapter's symbol, as in the .mod
# file. The housing adjustment costs are zero.
const β, γ, β2, η, j̄ = 0.99, 0.98, 0.95, 1.01, 0.1
const μ, υ, α, δ, ψ = 0.3, 0.03, 0.64, 0.03, 2.0
const m, m2, X̄, θ = 0.89, 0.55, 1.05, 0.75
const r_R, r_π, r_Y, ρ_j, ρ_A = 0.73, 0.27, 0.13, 0.85, 0.803
const κ = (1 - θ) * (1 - θ * β) / θ         # slope of the NKPC

# Steady state with Ȳ = 1 and H = 1. W and W2 are wage bills, QH, QH1 and QH2 values of housing.
const K̄ = μ / (X̄ * (1 / γ - (1 - δ)))
const W, W2 = (1 - μ - υ) / X̄, (1 - α) * (1 - μ - υ) / X̄
const G = 1 - γ - m * (β - γ)               # γυȲ/(X̄q̄h̄)
const G2 = 1 - β2 - m2 * (β - β2)           # jc̄″/(q̄h̄″)
const QH = γ * υ / (G * X̄)
const C̄ = (μ + υ) / X̄ - δ * K̄ - (1 - β) * m * QH
const C̄2 = W2 / (1 + (1 - β) * m2 * j̄ / G2)
const C̄1 = 1 - C̄ - C̄2 - δ * K̄
const QH1, QH2 = j̄ * C̄1 / (1 - β), j̄ * C̄2 / G2
const B, B2 = β * m * QH, β * m2 * QH2

read_results(file) = CSV.read(joinpath(@__DIR__, "..", "dynare", "iacoviello_full", "results",
                                       file), DataFrame)

"""
Collect equations a·EₜWₜ₊₁ = d·Wₜ, each given as `(next, now)` with the coefficients by
name, in the matrices A₀ and D₀ for the variables `names`.
"""
function system(names, equations)
    row(coefficients) = [Float64(get(coefficients, name, 0)) for name in names]
    stack(side) = permutedims(reduce(hcat, [row(Dict(pairs(equation[side]))) for equation in equations]))
    return stack(1), stack(2)
end

# The states with the ending _lag are dated t - 1. The debt to be repaid is D = R + b, which the
# borrowing constraint sets to D = E[q₊₁ + π₊₁] + h. Hence D2 - h2 = D - h.
const JUMPS = [:c, :c1, :c2, :q, :π, :X]
const STATES = [:R, :K_lag, :h_lag, :h2_lag, :D_lag, :j, :A]
const STATIC = [:Y, :L1, :L2, :I, :K, :v, :h, :h1, :h2, :D, :D2, :D2_lag]
const NAMES = [JUMPS; STATES; STATIC]

function solve_log_linear_model()
    s = (1 - α) * (1 - μ - υ)               # elasticity of output to L″; that to L′ is a
    a = α * (1 - μ - υ)
    # The multipliers are substituted out with the Euler equations for debt:
    # (1 - γ/β)(λ + R) = -c - γ/β (R - π₊₁ - c₊₁), and the same with β″ and c″.
    l, l2 = m * (β - γ) / (1 - γ / β), m2 * (β - β2) / (1 - β2 / β)
    e, e2 = m * (β - γ), m2 * (β - β2)
    # Expected inflation from the NKPC, then E c′₊₁ and E q₊₁ from the patient households:
    # π₊₁ = (π + κX)/β,  c′₊₁ = c′ + R - π₊₁,  βq₊₁ = q - c′ - (1 - β)(j - h′) + βc′₊₁.
    # They give D = q₊₁ + π₊₁ + h = q/β - c′/β - (1 - β)/β (j - h′) + c′ + R + h.
    dynamic = [
        ((π = β,), (π = 1, X = κ)),                                         # NKPC
        ((c1 = 1, π = 1), (c1 = 1, R = 1)),                                 # Euler, patient
        ((q = β, c1 = -β), (q = 1, c1 = -1, j = -(1 - β), h1 = 1 - β)),     # housing, patient
        ((q = β2 + e2, c2 = -β2 + l2 * β2 / β, π = e2 + l2 * β2 / β),       # housing, impatient
         (q = 1, c2 = -1 + l2, j = -G2, h2 = G2, R = e2 + l2 * β2 / β)),
        ((q = γ + e, c = -γ - G + l * γ / β, π = e + l * γ / β, Y = G, X = -G),   # entrepreneurs
         (q = 1, c = -1 + l, h = G, R = e + l * γ / β)),
        ((I = γ * δ * ψ, v = γ * (1 - δ), Y = 1 - γ * (1 - δ), X = -(1 - γ * (1 - δ)),
          c = -(1 - γ * (1 - δ))),                                          # capital
         (v = 1, K = γ * δ * ψ + 1 - γ * (1 - δ))),
        ((R = 1,), (R = r_R, π = (1 - r_R) * (1 + r_π), Y = (1 - r_R) * r_Y)),
        ((K_lag = 1,), (K = 1,)),
        ((h_lag = 1,), (h = 1,)),
        ((h2_lag = 1,), (h2 = 1,)),
        ((D_lag = 1,), (D = 1,)),
        ((j = 1,), (j = ρ_j,)),
        ((A = 1,), (A = ρ_A,))]
    static = [
        ((;), (c1 = 1, L1 = η, Y = -1, X = 1)),                             # labour markets
        ((;), (c2 = 1, L2 = η, Y = -1, X = 1)),
        ((;), (Y = 1, A = -1, K_lag = -μ, h_lag = -υ, L1 = -a, L2 = -s)),   # production
        ((;), (Y = 1, c = -C̄, c1 = -C̄1, c2 = -C̄2, I = -δ * K̄)),             # resources
        ((;), (K = 1, I = -δ, K_lag = -(1 - δ))),
        ((;), (v = 1, c = 1, I = -ψ, K_lag = ψ)),                           # investment
        ((;), (h = QH, h1 = QH1, h2 = QH2)),                                # housing market
        ((;), (D = -1, q = 1 / β, c1 = 1 - 1 / β, j = -(1 - β) / β, h1 = (1 - β) / β,
               R = 1, h = 1)),                                              # borrowing constraints
        ((;), (D2 = 1, h2 = -1, D = -1, h = 1)),
        ((;), (D2_lag = 1, h2_lag = -1, D_lag = -1, h_lag = 1)),
        ((;), (D = B, R = -B, c = -C̄, h = -QH, h_lag = QH, D_lag = -B / β, π = B / β,
               I = -δ * K̄, Y = 1 / X̄ - W, X = W - 1 / X̄)),                  # budget constraints
        ((;), (D2 = B2, R = -B2, c2 = -C̄2, h2 = -QH2, h2_lag = QH2, D2_lag = -B2 / β,
               π = B2 / β, Y = W2, X = -W2))]
    return solve_linear_re(system(NAMES, [dynamic; static])...;
                           n_jump = length(JUMPS), n_state = length(STATES))
end

"Percent responses in periods 0 to 39 to a shock of `size` percent to the state `shock`."
function responses(solution, shock, size)
    W = impulse_responses(solution, size * (STATES .== shock); periods = 40)
    x = DataFrame(W, NAMES)
    now, next = x[1:end-1, :], x[2:end, :]
    # The variables of the .mod file that the system above leaves out.
    now.C = (C̄ * now.c + C̄1 * now.c1 + C̄2 * now.c2) / (C̄ + C̄1 + C̄2)
    now.b, now.b2 = now.D - now.R, now.D2 - now.R
    now.w1, now.w2 = now.Y - now.X - now.L1, now.Y - now.X - now.L2
    multiplier(c, c_next, r) = (-c - r * (now.R - next.π - c_next)) / (1 - r) - now.R
    now.lambda = multiplier(now.c, next.c, γ / β)
    now.lambda2 = multiplier(now.c2, next.c2, β2 / β)
    return rename(now, :π => :pi)
end

const VARIABLES = [:c, :c1, :c2, :C, :h, :h1, :h2, :L1, :L2, :I, :K, :Y, :X, :b, :b2, :q, :R,
                   :w1, :w2, :pi, :v, :lambda, :lambda2, :j, :A]

@testset "Iacoviello's extended model: steady state" begin
    steady = Dict(Symbol(row.variable) => row.value
                  for row in eachrow(read_results("steady_state.csv")))
    q̄ = QH + QH1 + QH2
    expected = Dict(:Y => 1, :R => 1 / β, :K => K̄, :I => δ * K̄, :c => C̄, :c1 => C̄1, :c2 => C̄2,
                    :q => q̄, :h => QH / q̄, :h1 => QH1 / q̄, :h2 => QH2 / q̄, :b => B, :b2 => B2,
                    :lambda => (β - γ) / C̄, :lambda2 => (β - β2) / C̄2)
    for (name, value) in expected
        @test steady[name] ≈ value rtol = 1e-10
    end
end

@testset "Iacoviello's extended model: Dynare against the log-linear system" begin
    solution = solve_log_linear_model()
    for (file, shock, size) in [("monetary_irfs.csv", :R, 0.29),
                                ("productivity_irfs.csv", :A, 2.24),
                                ("housing_irfs.csv", :j, 24.89)]
        dynare, julia = read_results(file), responses(solution, shock, size)
        for name in VARIABLES
            @test dynare[!, name] ≈ julia[!, name] atol = 1e-8
        end
    end
end

@testset "Iacoviello's extended model: what the chapter says about the responses" begin
    monetary, productivity, housing =
        read_results.(["monetary_irfs.csv", "productivity_irfs.csv", "housing_irfs.csv"])

    # Policy shock: investment falls by a bit more than output, and both constraints tighten.
    @test monetary.I[1] < monetary.Y[1] < 0
    @test monetary.lambda[1] > 0 && monetary.lambda2[1] > 0

    # Productivity shock: output falls on impact and then rises, by up to half a percent.
    @test productivity.Y[1] < 0
    @test maximum(productivity.Y) ≈ 0.51 atol = 0.005
    @test all(<(0), productivity.I) && productivity.pi[1] < 0
    @test productivity.q[1] > 0 && productivity.c1[1] > 0 && productivity.h[1] < 0
    @test productivity.lambda[1] > 0

    # Housing preference shock: impatient households work more at a lower wage.
    @test housing.L2[1] > 2 && housing.w2[1] < -2 && abs(housing.w1[1]) < 0.1
    @test housing.h[1] > 0 > minimum(housing.h) && housing.Y[1] > 0 > minimum(housing.Y)
    # At its estimated size λ would become negative; at one third of it, it stays positive.
    @test minimum(housing.lambda) < -100 < minimum(housing.lambda) / 3
end

end
