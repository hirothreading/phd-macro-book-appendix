# The New Keynesian model with a lower bound on the interest rate and an AR(1) efficient real
# rate: the piecewise-linear solution in Julia against a solution that uses no guess, against
# closed forms, and against the paths that Dynare's OccBin wrote.

module TestNKELBOccBin

using Test, CSV, DataFrames

include(joinpath(@__DIR__, "..", "models", "elb_piecewise_linear", "model.jl"))

const MODELS = [
    NewKeynesianModel(), NewKeynesianModel(; ϕ_y = 0.25), NewKeynesianModel(; σ = 0.5),
    NewKeynesianModel(; σ = 2), NewKeynesianModel(; σ = 2, κ = 0.02),
]
const PERSISTENCE = [0.0, 0.5, 0.8, 0.9]

"""
The response of the output gap and inflation in the period of a unit shock without the bound, by
undetermined coefficients. The responses decline at the rate ρ_e.
"""
function linear_impact(m, ρ_e)
    (; β, σ, κ, ϕ_π, ϕ_y) = m
    Λ = 1 / ((σ * (1 - ρ_e) + ϕ_y) * (1 - β * ρ_e) + κ * (ϕ_π - ρ_e))
    return (; x = (1 - β * ρ_e) * Λ, π = κ * Λ)
end

"The largest fall in the real rate, as a positive number, for which the bound does not bind."
function largest_fall_without_bound(m, ρ_e)
    impact = linear_impact(m, ρ_e)
    return steady_state_rate(m) / (m.ϕ_π * impact.π + m.ϕ_y * impact.x)
end

"""
The path period by period, backwards from the linear solution in the last period. Given the next
period, the current one is a single equation in xₜ whose left-hand side,

    σxₜ + max(0, ρ + (ϕ_π κ + ϕ_y)xₜ + ϕ_π β πₜ₊₁),

is increasing. It therefore has exactly one solution, and no guess is needed.
"""
function path_without_guess(m, ϵ; ρ_e, periods)
    (; β, σ, κ, ϕ_π, ϕ_y) = m
    ρ, impact = steady_state_rate(m), linear_impact(m, ρ_e)
    x, π, i = zeros(periods), zeros(periods), zeros(periods)
    x_next, π_next = (impact.x, impact.π) .* (ρ_e^periods * ϵ)
    for t in periods:-1:1
        demand = σ * x_next + π_next + ρ + ρ_e^(t - 1) * ϵ       # σxₜ + iₜ
        x[t] = (demand - ρ - ϕ_π * β * π_next) / (σ + ϕ_π * κ + ϕ_y)
        if ρ + ϕ_π * (β * π_next + κ * x[t]) + ϕ_y * x[t] < 0
            x[t] = demand / σ
        end
        π[t] = β * π_next + κ * x[t]
        i[t] = demand - σ * x[t]
        x_next, π_next = x[t], π[t]
    end
    return (; x, π, i)
end

largest_difference(a, b) = maximum(name -> maximum(abs, a[name] - b[name]), (:x, :π, :i))

@testset "Linear path, closed form: ρ_e = $ρ_e" for ρ_e in PERSISTENCE, m in MODELS
    ϵ = -0.015
    path, impact = linear_path(m, ϵ; ρ_e, periods = 40), linear_impact(m, ρ_e)
    decline = ϵ * ρ_e .^ (0:39)
    @test path.x ≈ impact.x * decline atol = 1e-13
    @test path.π ≈ impact.π * decline atol = 1e-13
    @test path.r ≈ steady_state_rate(m) .+ decline atol = 1e-13
    rate = steady_state_rate(m) .+ (m.ϕ_π * impact.π + m.ϕ_y * impact.x) * decline
    @test path.i ≈ rate atol = 1e-13
end

@testset "Piecewise-linear path: ρ_e = $ρ_e" for ρ_e in PERSISTENCE, m in MODELS
    threshold = largest_fall_without_bound(m, ρ_e)
    for size in (0.5, 0.99, 1.01, 1.5, 3)
        ϵ = -size * threshold
        path = piecewise_linear_path(m, ϵ; ρ_e, periods = 100)
        @test largest_difference(path, path_without_guess(m, ϵ; ρ_e, periods = 100)) < 1e-10
        @test path.i ≈ max.(0, path.i_n) atol = 1e-12
        @test any(path.binding) == (size > 1)
        size < 1 && @test largest_difference(path, linear_path(m, ϵ; ρ_e, periods = 100)) == 0
    end
end

@testset "The same path from every starting guess" begin
    m = NewKeynesianModel()
    path = piecewise_linear_path(m, -0.015; ρ_e = 0.8)
    late, long, alternating = falses(200), falses(200), falses(200)
    late[50:60] .= true
    long[1:199] .= true
    alternating[1:2:21] .= true
    for guess in (late, long, alternating)
        other = piecewise_linear_path(m, -0.015; ρ_e = 0.8, guess)
        @test other.binding == path.binding
        @test largest_difference(other, path) < 1e-13
    end
end

@testset "Dynare: $file" for (file, fall, quarters_at_bound) in
                             [("small_fall.csv", 2, 0), ("large_fall.csv", 6, 4)]
    m, ρ_e = NewKeynesianModel(), 0.8
    dynare = CSV.read(joinpath(@__DIR__, "..", "dynare", "nk_elb_occbin", "results", file), DataFrame)
    periods = nrow(dynare)
    @test dynare.period == 0:periods-1

    # The files are in percent (x) and percent a year (the others), rounded to 12 decimals.
    path = piecewise_linear_path(m, -fall / 400; ρ_e)
    linear = linear_path(m, -fall / 400; ρ_e)
    expected = ["x" => 100path.x, "pi" => 400path.π, "i" => 400path.i, "i_n" => 400path.i_n,
                "r_e" => 400path.r, "x_linear" => 100linear.x, "pi_linear" => 400linear.π,
                "i_linear" => 400linear.i]
    @test Set(names(dynare)) == Set(["period"; "bound"; first.(expected)])
    for (column, values) in expected
        @test dynare[:, column] ≈ values[1:periods] atol = 1e-10 rtol = 0
    end

    @test dynare.bound == path.binding[1:periods]
    @test dynare.bound == (dynare.i .== 0)
    @test findall(==(1), dynare.bound) == 1:quarters_at_bound
    if quarters_at_bound == 0
        @test dynare.x == dynare.x_linear
        @test dynare.pi == dynare.pi_linear
        @test dynare.i == dynare.i_linear
    end
end

end
