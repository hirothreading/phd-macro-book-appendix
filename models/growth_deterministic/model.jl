# The deterministic growth model: steady state, linearised system, and the nonlinear model by value
# function iteration. Capital Kₜ is the stock at the start of period t.

using BookCode, LinearAlgebra

"Parameters, with the values the book uses."
@kwdef struct GrowthParameters
    σ::Float64 = 1.0     # inverse of the intertemporal elasticity of substitution
    β::Float64 = 0.95    # discount factor
    δ::Float64 = 0.1     # depreciation rate
    α::Float64 = 0.33    # capital share
end

"""
The steady state: the marginal product of capital `rk`, capital `K` and consumption `C`.
The Euler equation gives r̄ᵏ = 1/β - 1 + δ = αK̄^(α-1), the resource constraint C̄ = K̄^α - δK̄.
"""
function steady_state(p::GrowthParameters)
    (; β, δ, α) = p
    rk = 1 / β - 1 + δ
    K = (rk / α)^(1 / (α - 1))
    C = K^α - δ * K
    return (; rk, K, C)
end

"The matrix B of EₜXₜ₊₁ = B Xₜ, with Xₜ = (Ĉₜ, K̂ₜ) in log deviations from the steady state."
function linearised_system(p::GrowthParameters)
    (; σ, β, α) = p
    (; rk, K, C) = steady_state(p)
    return [1-(C/K)*β*(α-1)*rk/σ  (α-1)*rk/σ
            -C/K                  1/β]
end

"""
The linearised policy function in levels, C = C̄ + φ(C̄/K̄)(K - K̄), where Ĉₜ = φK̂ₜ is the
Blanchard-Kahn solution.
"""
function linear_policy(p::GrowthParameters)
    φ = only(solve_linear_re(linearised_system(p); n_jump = 1).Φ)
    (; K, C) = steady_state(p)
    return capital -> C + φ * (C / K) * (capital - K)
end

utility(C, σ) = σ == 1 ? log(C) : C^(1 - σ) / (1 - σ)

"""
    value_function_iteration(p; ...) -> (; K, V, policy)

Solve the Bellman equation of the nonlinear model,

    V(K) = max over K′ of u(K^α + (1-δ)K - K′) + βV(K′),

on `n_grid` points for K between `lowest` and `highest` times the steady state. Start from
V = u(K^α)/(1-β), and repeat until V changes by less than `tolerance` at every point. A cubic
spline in ln K gives V between the points, so K′ need not be on the grid. Returns the grid,
the value at each point, and consumption as a function of capital, `policy(K)`.
"""
function value_function_iteration(p::GrowthParameters; n_grid = 201, lowest = 0.1,
                                  highest = 2.0, tolerance = 1e-9, max_iterations = 2000)
    (; σ, β, δ, α) = p
    K̄ = steady_state(p).K
    lnK = range(log(lowest * K̄), log(highest * K̄); length = n_grid)
    K = exp.(lnK)
    resources = K .^ α .+ (1 - δ) .* K

    V = utility.(K .^ α, σ) ./ (1 - β)
    for _ in 1:max_iterations
        V_between = cubic_spline(lnK, V)
        solutions = map(resources) do available
            value(K′) = utility(available - K′, σ) + β * V_between(log(K′))
            maximise(value, K[1], min(K[end], available - 1e-8))
        end
        V_new = last.(solutions)
        change = maximum(abs, V_new - V)
        V = V_new
        if change < tolerance
            C_between = cubic_spline(lnK, resources - first.(solutions))
            return (; K, V, policy = capital -> C_between(log(capital)))
        end
    end
    error("Value function iteration did not converge in $max_iterations iterations.")
end

"Golden-section search for the maximum of a single-peaked `f` on [a, b]. Returns (x, f(x))."
function maximise(f, a, b; tolerance = 1e-9)
    ratio = (sqrt(5) - 1) / 2
    x1, x2 = b - ratio * (b - a), a + ratio * (b - a)
    f1, f2 = f(x1), f(x2)
    while b - a > tolerance
        if f1 > f2      # the maximum is to the left of x2
            b, x2, f2 = x2, x1, f1
            x1 = b - ratio * (b - a)
            f1 = f(x1)
        else            # the maximum is to the right of x1
            a, x1, f1 = x1, x2, f2
            x2 = a + ratio * (b - a)
            f2 = f(x2)
        end
    end
    x = (a + b) / 2
    return x, f(x)
end

"The natural cubic spline through (x, y), as a function. `x` is evenly spaced."
function cubic_spline(x::AbstractRange, y)
    h, n = step(x), length(x)
    # Second derivatives at the points: zero at both ends, and such that the slopes match.
    curvature = zeros(n)
    changes = [6 * (y[i-1] - 2y[i] + y[i+1]) / h^2 for i in 2:n-1]
    curvature[2:n-1] = SymTridiagonal(fill(4.0, n - 2), fill(1.0, n - 3)) \ changes

    return function (point)
        i = clamp(floor(Int, (point - x[1]) / h) + 1, 1, n - 1)
        right = (point - x[i]) / h
        left = 1 - right
        return left * y[i] + right * y[i+1] +
               h^2 / 6 * ((left^3 - left) * curvature[i] + (right^3 - right) * curvature[i+1])
    end
end
