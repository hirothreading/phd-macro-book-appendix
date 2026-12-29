# The piecewise-linear method of Guerrieri and Iacoviello (2015) for the three-equation New
# Keynesian model with a lower bound on the interest rate:
#
#     xₜ = Eₜxₜ₊₁ - (iₜ - Eₜπₜ₊₁ - rₜ)/σ,       πₜ = βEₜπₜ₊₁ + κxₜ,
#     iₜ = max(0, ρ + ϕ_π πₜ + ϕ_y xₜ),        rₜ = (1-ρ_e)ρ + ρ_e rₜ₋₁ + ϵₜ.
#
# The second argument of the maximum is the notional rate, i_n below.
#
# In the reference regime the bound is slack, in the alternative regime it binds. With all rates in
# deviation from ρ and Y = (x, π, i, r), the model is, in each regime,
#
#     A EₜYₜ₊₁ + B Yₜ + C Yₜ₋₁ + D + E ϵₜ = 0.
#
# The shock arrives in the first period and is a surprise. Everyone then expects no further shocks
# and a return to the reference regime for good.

using LinearAlgebra

# For the parameters and the steady-state real rate, unless another model has included it already
isdefined(@__MODULE__, :NewKeynesianModel) || include("../elb_coherency/model.jl")

"The matrices A, B, C and the vectors D, E of one regime. The regimes differ in the third row."
function regime_system(m::NewKeynesianModel, ρ_e; binding)
    (; β, σ, κ, ϕ_π, ϕ_y) = m
    #    x     π     i    r
    A = [1     1/σ   0    0            # dynamic IS equation
         0     β     0    0            # Phillips curve
         0     0     0    0            # interest rate
         0     0     0    0]           # efficient real rate
    B = [-1    0    -1/σ  1/σ
         κ    -1     0    0
         ϕ_y   ϕ_π  -1    0
         0     0     0   -1]
    C = [zeros(3, 4); 0 0 0 ρ_e]
    D = zeros(4)
    if binding                         # i = 0, that is, i - ρ = -ρ
        B[3, :] = [0, 0, -1, 0]
        D[3] = -steady_state_rate(m)
    end
    return (; A, B, C, D, E = [0, 0, 0, 1])
end

"The matrix P of the solution without the bound, Yₜ = P Yₜ₋₁ + R ϵₜ, by iterating backwards."
function reference_solution((; A, B, C))
    P = zero(A)
    for _ in 1:10_000
        P_new = -(A * P + B) \ C
        norm(P_new - P) < 1e-15 && return P_new
        P = P_new
    end
    error("The solution of the reference regime did not converge.")
end

"""
    path_given_regimes(reference, alternative, binding, ϵ) -> Matrix

The path of Y after the shock `ϵ`, one column per period, if the bound binds in the periods in which
`binding` is true and in no other. Backwards from the last period, in which Yₜ₊₁ = P Yₜ, the
solution in each period is Yₜ = Pₜ Yₜ₋₁ + dₜ. Then forwards from the steady state, Y₀ = 0.
"""
function path_given_regimes(reference, alternative, binding, ϵ)
    T = length(binding)
    P, d = Vector{Matrix{Float64}}(undef, T), Vector{Vector{Float64}}(undef, T)
    P_next, d_next = reference_solution(reference), zeros(4)
    for t in T:-1:1
        (; A, B, C, D, E) = binding[t] ? alternative : reference
        shock = t == 1 ? ϵ : 0.0
        P[t] = -(A * P_next + B) \ C
        d[t] = -(A * P_next + B) \ (A * d_next + D + E * shock)
        P_next, d_next = P[t], d[t]
    end
    Y, Y_previous = zeros(4, T), zeros(4)
    for t in 1:T
        Y[:, t] = Y_previous = P[t] * Y_previous + d[t]
    end
    return Y
end

"""
    piecewise_linear_path(m, ϵ; ρ_e, periods = 200, guess = falses(periods), maxit = 30)
        -> (; x, π, i, i_n, r, binding, guesses)

The path after a shock `ϵ` to the efficient real rate with persistence `ρ_e`, by guess and verify:

 1. Guess the periods in which the bound binds.
 2. Solve the model for the guess.
 3. Compare. A period in which the bound was assumed to be slack becomes a binding one if the
    notional rate is negative, and a binding one becomes slack if the notional rate is positive.
 4. Stop if nothing changed. Otherwise the result is the next guess.

`guesses` has all the guesses, the last of which is the solution. The first element of each path is
the period of the shock. Rates and inflation are per quarter and in levels.
"""
function piecewise_linear_path(m::NewKeynesianModel, ϵ; ρ_e, periods = 200, guess = falses(periods),
                               maxit = 30, tolerance = 1e-8)
    reference = regime_system(m, ρ_e; binding = false)
    alternative = regime_system(m, ρ_e; binding = true)
    ρ = steady_state_rate(m)
    guesses = [BitVector(guess)]
    for _ in 1:maxit
        binding = guesses[end]
        x, π, i, r = eachrow(path_given_regimes(reference, alternative, binding, ϵ))
        i_n = @. ρ + m.ϕ_π * π + m.ϕ_y * x
        update = @. ifelse(binding, i_n <= tolerance, i_n < -tolerance)
        if update == binding
            binding[end] && error("The bound still binds in the last period: use more periods.")
            return (; x = collect(x), π = collect(π), i = i .+ ρ, i_n, r = r .+ ρ, binding, guesses)
        end
        update in guesses && error("The guesses go round in a circle.")
        push!(guesses, update)
    end
    error("No solution after $maxit guesses.")
end

"The path without the bound, for the same shock."
function linear_path(m::NewKeynesianModel, ϵ; ρ_e, periods = 200)
    reference = regime_system(m, ρ_e; binding = false)
    x, π, i, r = eachrow(path_given_regimes(reference, reference, falses(periods), ϵ))
    ρ = steady_state_rate(m)
    return (; x = collect(x), π = collect(π), i = i .+ ρ, r = r .+ ρ)
end
