# The liquidity model of Del Negro, Eggertsson, Ferrero and Kiyotaki (2017): the paths that Dynare
# computes against the equations of the chapter written out and solved here with Newton's method,
# the calibration targets, and the statements that the chapter makes.

module TestDefkLiquidity

using Test, CSV, DataFrames, LinearAlgebra, SparseArrays

const FOLDER = joinpath(@__DIR__, "..", "dynare", "defk_liquidity")
include(joinpath(FOLDER, "steady_state.jl"))

const (; β, γ, δ, θ, ϕ, ϰ) = STEADY_STATE_PARAMETERS
const σ, υ, ω, S2, ϵp, ϵw = 1.0, 1.0, 1.0, 0.75, 0.1, 0.1
const ψπ, ψy, ψτ = 1.5, 0.125, 0.1
const SHOCK, PERIODS = -0.218, 600

# Stocks are dated at the end of the period, as in the .mod file.
const NAMES = (:C, :I, :H, :Y, :τ, :K, :N, :Ng, :L, :R, :q, :pI, :w, :rk, :Rk, :mc, :Λ, :Π, :Πw,
               :X1p, :X2p, :X1w, :X2w, :Δ)
const n = length(NAMES)
named(x) = NamedTuple{NAMES}(Tuple(x))

"The steady state, with the auxiliary variables for the probabilities ζp and ζw of no change."
function steady_state(ζp, ζw)
    (; q, r_k, R) = steady_state_prices(0.4; STEADY_STATE_PARAMETERS...)
    mc = 1 / (1 + ϵp)
    K_Y = γ / r_k
    w = (1 - γ) * (mc * K_Y^γ)^(1 / (1 - γ))
    H_Y = (1 - γ) / w
    # The wage is a markup over the marginal rate of substitution, ω [H/(1-ϰ)]^υ C^σ.
    Y = (w / ((1 + ϵw) * ω * (H_Y / (1 - ϰ))^υ * (1 - δ * K_Y)^σ))^(1 / (υ + σ))
    C, K, H, L = (1 - δ * K_Y) * Y, K_Y * Y, H_Y * Y, 1.6 * Y
    Xp = C^-σ * Y * mc / (1 - β * ζp)
    Xw = C^-σ * w * H / (1 + ϵw) / (1 - β * ζw)
    return (; C, I = δ * K, H, Y, τ = (R - 1) * L, K, N = K, Ng = 0.0, L, R, q, pI = 1.0, w,
            rk = r_k, Rk = r_k, mc, Λ = 1 / (β * R) - 1, Π = 1.0, Πw = 1.0, X1p = Xp, X2p = Xp,
            X1w = Xw, X2w = Xw, Δ = 1.0)
end

"""
The 24 equilibrium conditions, in the order in which the chapter lists them. `l`, `x` and `f` are
the variables of the last, this and the next period, `ϕ0` and `ϕ1` resaleability in this and the
next, `s` the steady state.
"""
function conditions(l, x, f, ϕ0, ϕ1, s; ψk, ζp, ζw, bound)
    i = x.I / s.I
    S, S1 = S2 / 2 * (i - 1)^2, S2 * (i - 1)
    Γ = s.K^γ * s.H^(1 - γ) - s.Y
    repay = l.R * l.L / x.Π
    rule = s.R * x.Π^ψπ * (x.Y / s.Y)^ψy
    reset_p = (1 - ζp * x.Π^(1 / ϵp)) / (1 - ζp)
    reset_w = (1 - ζw * x.Πw^(1 / ϵw)) / (1 - ζw)
    m = β * (x.C / f.C)^σ                                       # stochastic discount factor
    return [
        x.R - (bound && real(rule) < 1 ? 1 : rule),
        x.Ng - ψk * (ϕ0 - ϕ),
        x.K - (1 - δ) * l.K - x.I,
        x.K - x.N - x.Ng,
        x.Y - x.C - (1 + S) * x.I,
        x.Λ - ϰ * (x.q - x.pI) / (x.pI - θ * x.q),
        1 - m * x.R / f.Π * (1 + f.Λ),
        x.q - m * (f.Rk + (1 - δ) * f.q + f.Λ * (f.Rk + ϕ1 * (1 - δ) * f.q)),
        x.I * (x.pI - θ * x.q) - ϰ * ((x.Rk + (1 - δ) * x.q * ϕ0) * l.N + repay - x.τ),
        reset_w^(-ϵw - (1 + ϵw) * υ) - x.X1w / x.X2w,
        x.X1w - ω / (1 - ϰ)^υ * x.H^(1 + υ) - β * ζw * f.Πw^((1 + ϵw) * (1 + υ) / ϵw) * f.X1w,
        x.X2w - x.C^-σ * x.w * x.H / (1 + ϵw) - β * ζw * f.Πw^(1 / ϵw) * f.X2w,
        l.K / x.H - γ / (1 - γ) * x.w / x.rk,
        x.mc - (x.rk / γ)^γ * (x.w / (1 - γ))^(1 - γ),
        reset_p^-ϵp - x.X1p / x.X2p,
        x.X1p - x.C^-σ * x.Y * x.mc - β * ζp * f.Π^((1 + ϵp) / ϵp) * f.X1p,
        x.X2p - x.C^-σ * x.Y / (1 + ϵp) - β * ζp * f.Π^(1 / ϵp) * f.X2p,
        x.w / l.w - x.Πw / x.Π,
        l.K^γ * x.H^(1 - γ) - Γ - x.Δ * x.Y,
        x.Δ - ζp * l.Δ * x.Π^((1 + ϵp) / ϵp) - (1 - ζp) * reset_p^(1 + ϵp),
        x.pI - 1 - S - S1 * i,
        (x.Rk - x.rk) * l.K - (x.Y - x.w * x.H - x.rk * l.K + x.pI * x.I - x.I * (1 + S)),
        x.q * x.Ng + repay - x.τ - (x.Rk + (1 - δ) * x.q) * l.Ng - x.L,
        x.τ - s.τ - ψτ * (repay - s.R * s.L - x.q * l.Ng)]
end

"""
Solve for the path back to the steady state: stack the conditions of all periods and apply
Newton's method, with exact derivatives from complex steps. Returns one column per period.
"""
function solve_path(; ψk = -4.801, ρ = 0.9534, ζp = 0.75, ζw = 0.75, bound = true)
    s = steady_state(ζp, ζw)
    s_vector = collect(Float64, s)
    resaleability(t) = ϕ + SHOCK * ρ^(t - 1)
    residual(l, x, f, t) = conditions(named(l), named(x), named(f), resaleability(t),
                                      resaleability(t + 1), s; ψk, ζp, ζw, bound)
    @assert norm(conditions(s, s, s, ϕ, ϕ, s; ψk, ζp, ζw, bound), Inf) < 1e-12

    X = repeat(s_vector, 1, PERIODS)
    column(X, t) = 1 <= t <= PERIODS ? X[:, t] : s_vector
    window(X, t) = [column(X, t - 1), column(X, t), column(X, t + 1)]
    stacked(X) = reduce(vcat, [residual(window(X, t)..., t) for t in 1:PERIODS])

    for _ in 1:50
        F = stacked(X)
        norm(F, Inf) < 1e-12 && return X, s
        rows, columns, values = Int[], Int[], Float64[]
        for t in 1:PERIODS, (lead, shifted) in enumerate(t-1:t+1), j in 1:n
            1 <= shifted <= PERIODS || continue
            arguments = [ComplexF64.(x) for x in window(X, t)]
            arguments[lead][j] += 1e-30im
            derivative = imag.(residual(arguments..., t)) / 1e-30
            for i in findall(!iszero, derivative)
                push!(rows, (t - 1) * n + i)
                push!(columns, (shifted - 1) * n + j)
                push!(values, derivative[i])
            end
        end
        step = reshape(sparse(rows, columns, values) \ F, n, PERIODS)
        X = X - admissible(λ -> stacked(X - λ * step), norm(F)) * step
    end
    error("Newton's method did not converge.")
end

"The largest step length 1, 1/2, 1/4, ... at which the conditions are defined and not far worse."
function admissible(residuals, norm_now)
    λ = 1.0
    while λ > 1e-4
        F = try
            residuals(λ)
        catch exception
            exception isa DomainError || rethrow()
            [Inf]
        end
        norm(F) < 1.5 * norm_now && return λ
        λ /= 2
    end
    error("Newton's method found no admissible step.")
end

"The columns of the CSV files, from a solution of `solve_path`."
function responses((X, s))
    now, next = 1:41, 2:42
    level(name) = X[findfirst(==(name), NAMES), :]
    percent(name) = 100 * log.(level(name)[now] / s[name])
    annual(rate) = 400 * (rate .- 1)
    capital = [s.K; level(:K)[now[1:end-1]]]
    nominal_value = cumprod(level(:Π))[now] .* level(:q)[now] .* capital
    return DataFrame(
        Y = percent(:Y), C = percent(:C), I = percent(:I), H = percent(:H), w = percent(:w),
        q = percent(:q), Pi = annual(level(:Π)[now]), R = annual(level(:R)[now]),
        real_rate = annual(level(:R)[now] ./ level(:Π)[next]),
        convenience_yield = 40000 * (level(:Λ)[next] .- s.Λ),
        value_of_capital = 100 * log.(nominal_value / (s.q * s.K)),
        purchases = 100 * level(:q)[now] .* level(:Ng)[now] / (4 * s.Y))
end

read_results(file) = CSV.read(joinpath(FOLDER, "results", file), DataFrame)

const NO_PURCHASES, LONG_CRISIS, NO_BOUND = (ψk = 0.0,), (ρ = 0.9844,), (bound = false,)

const SCENARIOS = [
    "baseline.csv" => (;),
    "no_purchases.csv" => NO_PURCHASES,
    "long_crisis.csv" => LONG_CRISIS,
    "long_crisis_no_purchases.csv" => (; LONG_CRISIS..., NO_PURCHASES...),
    "no_bound.csv" => NO_BOUND,
    "no_bound_no_purchases.csv" => (; NO_BOUND..., NO_PURCHASES...),
    "flexible_no_purchases.csv" => (; NO_BOUND..., NO_PURCHASES..., ζp = 0.0, ζw = 0.0)]

@testset "Liquidity model: Dynare against Newton's method on the chapter's equations" begin
    for (file, options) in SCENARIOS
        dynare, julia = read_results(file), responses(solve_path(; options...))
        for name in names(julia)
            @test dynare[!, name] ≈ julia[!, name] atol = 1e-6
        end
    end
end

@testset "Liquidity model: steady state and calibration targets" begin
    s = steady_state(0.75, 0.75)
    dynare = read_results("steady_state.csv")
    dynare_names = [:C, :I, :H, :Y, :τ, :K, :N, :Ng, :L, :R, :q, :pI, :w, :rk, :Rk, :mc, :Λ, :Π,
                    :Πw, :X1p, :X2p, :X1w, :X2w, :Δ]
    for (i, name) in enumerate(dynare_names)
        @test dynare.value[i] ≈ s[name] atol = 1e-8
    end

    yield(ratio) = steady_state_prices(ratio; STEADY_STATE_PARAMETERS...).convenience_yield
    @test yield(0.4) ≈ 0.458 atol = 0.0005
    @test yield(0.551) > 0 && yield(0.553) == 0                       # b₂ = 0.552
    @test 400 * (s.R - 1) ≈ 2.20 atol = 0.005                         # real interest rate
    @test s.I / s.Y ≈ 0.264 atol = 0.0005
    @test s.w * s.H / s.Y ≈ 0.66 atol = 0.0005
    @test 100 * s.L / (s.L + s.q * s.K) ≈ 12.54 atol = 0.005          # liquidity share
end

@testset "Liquidity model: what the chapter says about the responses" begin
    paths = Dict(file => read_results(file) for (file, _) in SCENARIOS)
    baseline, no_purchases = paths["baseline.csv"], paths["no_purchases.csv"]
    long, long_no_purchases = paths["long_crisis.csv"], paths["long_crisis_no_purchases.csv"]
    flexible = paths["flexible_no_purchases.csv"]

    # The bound binds for 6 quarters and for 20; purchases are 10 percent of annual output.
    quarters_at_bound(path) = count(==(0), path.R)
    @test quarters_at_bound(baseline) == 6 && quarters_at_bound(long) == 20
    @test baseline.purchases[1] ≈ 10 atol = 0.1

    # Impact responses, and those that the authors report in Table A-1 of their online appendix.
    published = (Y = -4.41, C = -1.32, I = -14.17, Pi = -2.51, value_of_capital = -1.80,
                 convenience_yield = 180)
    for (name, value) in pairs(published)
        @test baseline[1, name] ≈ value rtol = 0.04
    end
    @test no_purchases.Y[1] ≈ -5.78 rtol = 0.01
    @test no_purchases.Pi[1] ≈ -3.50 rtol = 0.01

    # Purchases do far more in the long crisis.
    @test long.Y[1] - long_no_purchases.Y[1] > 6 * (baseline.Y[1] - no_purchases.Y[1])

    # With flexible prices consumption rises, output hardly moves and the natural rate is negative.
    @test flexible.C[1] > 1.5 && -1.1 < minimum(flexible.Y[1:16]) && flexible.real_rate[1] < -1
    @test no_purchases.C[1] < -2 && no_purchases.real_rate[1] > 400 * (steady_state(0, 0).R - 1)

    # Without the bound output falls by about half as much.
    @test paths["no_bound_no_purchases.csv"].Y[1] / no_purchases.Y[1] ≈ 0.52 atol = 0.01
end

end
