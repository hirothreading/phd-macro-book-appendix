# Optimal policy at the lower bound when the path of the efficient real rate is known: the solver
# against the model's equations and first-order conditions, against the matrix solution of Galí
# (2015), and against direct minimisation of the loss over the path of the interest rate, which uses
# no first-order condition.

module TestELBPerfectForesight

using Test, LinearAlgebra, Random

include(joinpath(@__DIR__, "..", "models", "elb_coherency", "model.jl"))        # to be used together
include(joinpath(@__DIR__, "..", "models", "elb_perfect_foresight", "model.jl"))

const MODELS = [
    PerfectForesightModel(), PerfectForesightModel(; σ = 2), PerfectForesightModel(; σ = 0.5),
    PerfectForesightModel(; σ = 2, κ = 0.02, ϑ = 0.02 / 9),
    PerfectForesightModel(; α₁ = 0.1, α₂ = 0.2), PerfectForesightModel(; σ = 2, α₁ = 0.05),
    PerfectForesightModel(; σ = 0.5, α₂ = 0.1),
]
const RHO = -log(0.99)
const REAL_RATES = [known_fall(), [fill(RHO, 3); fill(-0.02, 4)], [-0.02, -0.01, 0.02, 0.02, 0.015, -0.02, -0.01]]

"x and π for a path of the interest rate, solved backwards from the values after its last period."
function outcomes(m, r, i, x_after = 0.0, π_after = 0.0)
    (; β, σ, κ, α₁, α₂) = m
    x, π = zeros(length(i)), zeros(length(i))
    for t in reverse(eachindex(i))
        x[t] = (1 - α₁) * x_after - (i[t] - π_after - r[t]) / σ
        π[t] = β * (1 - α₂) * π_after + κ * x[t]
        x_after, π_after = x[t], π[t]
    end
    return x, π
end

"The largest violation of the equations of the model in all periods but the last, one by one."
function model_error(m, path)
    (; β, σ, κ, α₁, α₂) = m
    (; x, π, i, r) = path
    return maximum(1:length(x)-1) do t
        max(abs(x[t] - (1 - α₁) * x[t+1] + (i[t] - π[t+1] - r[t]) / σ),
            abs(π[t] - β * (1 - α₂) * π[t+1] - κ * x[t]))
    end
end

"The largest violation of the first-order conditions under commitment, written out one by one."
function condition_error(m, path; ξ_prev = 0.0, ζ_prev = 0.0)
    (; β, σ, κ, ϑ, α₁, α₂) = m
    errors = map(eachindex(path.x)) do t
        ξ₋, ζ₋ = t == 1 ? (ξ_prev, ζ_prev) : (path.ξ[t-1], path.ζ[t-1])
        max(abs(-path.π[t] + path.ξ[t] - (1 - α₂) * ξ₋ + ζ₋ / (β * σ)),
            abs(-ϑ * path.x[t] - κ * path.ξ[t] - path.ζ[t] + (1 - α₁) * ζ₋ / β))
    end
    return maximum(errors)
end

complementary(path) = all(>=(-1e-12), path.ζ) && all(>=(-1e-12), path.i) && all(iszero, path.ζ .* path.i)

"Minimise |Ku + b|² over u ≥ 0 with the active-set method of Lawson and Hanson."
function nonnegative_least_squares(K, b)
    u, free = zeros(size(K, 2)), falses(size(K, 2))
    scale = norm(K' * b, Inf)
    for _ in 1:1000
        gradient = -K' * (K * u + b)
        gradient[free] .= -Inf
        maximum(gradient) < 1e-13 * scale && return u
        free[argmax(gradient)] = true
        while true
            trial = zeros(length(u))
            trial[free] = -(K[:, free] \ b)
            all(trial[free] .> 0) && (u = trial; break)
            blocked = findall(free .& (trial .<= 0))
            step = minimum(u[k] / (u[k] - trial[k]) for k in blocked)
            u += step * (trial - u)
            free[free.&(u.<=1e-15)] .= false
        end
    end
    error("No convergence.")
end

"The interest rates of periods 0 to T that minimise the loss, with x = π = 0 after period T."
function minimise_loss(m, r, T)
    r = extend_rate(m, r, T)
    weights = [sqrt.(m.ϑ * m.β .^ (0:T)); sqrt.(m.β .^ (0:T))]
    stacked(r, i) = weights .* reduce(vcat, outcomes(m, r, i))
    K = reduce(hcat, [stacked(zero(r), [float(s == t) for s in 0:T]) for t in 0:T])
    # Later rates have far larger effects than early ones, so the columns are scaled to length one.
    lengths = norm.(eachcol(K))
    return nonnegative_least_squares(K ./ lengths', stacked(r, zeros(T + 1))) ./ lengths
end

@testset "Optimal policy at the lower bound with perfect foresight" begin

@testset "First-order conditions, slackness and the equations of the model" begin
    for m in MODELS, r in REAL_RATES
        path = commitment_path(m, r)
        @test model_error(m, path) < 1e-12
        @test condition_error(m, path) < 1e-12
        @test complementary(path)
        # The path is the same when it is computed for more periods.
        longer = commitment_path(m, r; periods = length(path.x) + 30)
        @test longer.x[1:length(path.x)] ≈ path.x atol = 1e-12
        @test complementary(longer)
        @test loss(m, longer) ≈ loss(m, path)
        @test condition_error(m, longer) < 1e-12
    end
end

@testset "Direct minimisation of the loss gives the same path" begin
    for m in MODELS, r in REAL_RATES
        T = m.κ < 0.1 ? 30 : 20         # x and π take longer to die out if prices are stickier
        path, i = commitment_path(m, r; periods = T + 1), minimise_loss(m, r, T)
        x, π = outcomes(m, extend_rate(m, r, T), i)
        @test maximum(abs, i[1:12] - path.i[1:12]) < 1e-8
        @test maximum(abs, x[1:12] - path.x[1:12]) < 1e-8
        @test maximum(abs, π[1:12] - path.π[1:12]) < 1e-8
    end
end

@testset "No feasible change of the interest rate path lowers the objective" begin
    rng = MersenneTwister(14)
    for m in MODELS, (ξ_prev, ζ_prev) in ((0.0, 0.0), (0.004, 0.002), (-0.01, 0.0))
        (; β, σ, ϑ, α₁, α₂) = m
        r = known_fall()
        path = commitment_path(m, r; ξ_prev, ζ_prev)
        n = 20
        # Inherited multipliers add a linear term in x₀ and π₀: the promises made before period 0.
        function objective(i)
            x, π = outcomes(m, path.r[1:n], i, path.x[n+1], path.π[n+1])
            return sum(β^(t - 1) * (π[t]^2 + ϑ * x[t]^2) / 2 for t in 1:n) +
                   (1 - α₂) * ξ_prev * π[1] - ζ_prev / β * ((1 - α₁) * x[1] + π[1] / σ)
        end
        lowest = objective(path.i[1:n])
        for size in (1e-4, 1e-3, 1e-2), _ in 1:100
            i = max.(0, path.i[1:n] + size * randn(rng, n) .* (rand(rng, n) .< 0.3))
            @test objective(i) >= lowest - 1e-16
        end
    end
end

@testset "Matrices and the search for the exit date" begin
    for m in MODELS, r_L in (-0.01, -0.02), t_Z in (0, 5)
        r = known_fall(; r_L, t_Z)
        path = commitment_path(m, r; periods = 60)
        passes = filter(t_Z:40) do t_C
            guess = exit_date_path(m, r, t_C)
            @test abs(guess.ζ[end]) < 1e-9          # implied, not imposed
            all(>=(0), guess.ζ[1:end-1]) && guess.i[end] >= 0
        end
        t_C = only(passes)
        @test findall(path.binding) == 1:t_C+1
        guess = exit_date_path(m, r, t_C)
        for variable in (:x, :π, :ξ, :ζ, :i)
            @test guess[variable] ≈ path[variable][1:t_C+2] atol = 1e-12
        end
    end
end

@testset "The table of guesses for the exit date" begin
    m, r = PerfectForesightModel(), known_fall()
    checks = [exit_date_check(m, r, t_C) for t_C in 5:9]
    @test [1e4 * c.smallest_ζ for c in checks] ≈ [9.4, 6.2, 2.0, -1.9, -7.3] atol = 0.05 norm = x -> maximum(abs, x)
    @test [400 * c.next_rate for c in checks] ≈ [-9.4, -3.0, 2.9, 7.9, 12.0] atol = 0.05 norm = x -> maximum(abs, x)
    @test findlast(commitment_path(m, r).binding) - 1 == 7     # the only guess that passes
end

@testset "Only one of all patterns of binding periods passes" begin
    for m in MODELS[[1, 2, 5]]
        r = known_fall(; t_Z = 3)
        passes = filter(0:2^10-1) do number
            binding = [digits(Bool, number; base = 2, pad = 10); falses(6)]
            path = path_given_binding(m, r, binding)
            all(>=(0), path.ζ) && all(>=(0), path.i)
        end
        @test digits(Bool, only(passes); base = 2, pad = 10) == commitment_path(m, r).binding[1:10]
    end
end

@testset "The plan continues itself from its own multipliers" begin
    for m in MODELS, r in REAL_RATES, s in (1, 3, 6, 8)
        path = commitment_path(m, r)
        rest = commitment_path(m, r[s+1:end]; ξ_prev = path.ξ[s], ζ_prev = path.ζ[s])
        n = min(length(rest.x), length(path.x) - s)
        for variable in (:x, :π, :i, :ξ, :ζ)
            @test rest[variable][1:n] ≈ path[variable][s+1:s+n] atol = 1e-12
        end
    end
end

@testset "Random models, real rates and inherited multipliers" begin
    rng = MersenneTwister(15)
    blocks = Set{Int}()
    for _ in 1:500
        m = PerfectForesightModel(; β = 0.95 + 0.045rand(rng), σ = 0.3 + 3rand(rng), κ = 0.01 + 0.3rand(rng),
                                  ϑ = 10^(-3 + 2rand(rng)), α₁ = 0.3rand(rng), α₂ = 0.3rand(rng))
        r, ξ_prev, ζ_prev = 0.06rand(rng, rand(rng, 0:15)) .- 0.03, 0.05randn(rng), 0.03rand(rng)
        path = commitment_path(m, r; ξ_prev, ζ_prev)
        @test complementary(path) && condition_error(m, path; ξ_prev, ζ_prev) < 1e-10 && model_error(m, path) < 1e-10
        push!(blocks, count(==(1), diff([false; path.binding])))
    end
    @test maximum(blocks) > 1       # the bound can bind, stop binding and bind again
end

@testset "After the bound: the price-level form" begin
    for m in MODELS[1:4]
        (; β, σ, κ, ϑ) = m
        path = commitment_path(m, known_fall())
        γ = ϑ / (ϑ * (1 + β) + κ^2)
        δ = (1 - sqrt(1 - 4β * γ^2)) / (2γ * β)
        @test stable_root(m) ≈ δ
        price = cumsum(path.π)                                   # relative to the period before the fall
        target = [0; cumsum(path.ζ)[1:end-1]] / (β * σ)          # raised by every period at the bound
        @test price - target ≈ path.ξ atol = 1e-14
        slack = findlast(path.binding)+2:length(path.x)          # from t_C+2 on
        @test path.x[slack] ≈ -κ / ϑ * (price - target)[slack] atol = 1e-14
        @test path.ξ[slack] ≈ δ * path.ξ[slack.-1] atol = 1e-14
        # The targeting rule of Eggertsson and Woodford (2003, equations 32 to 34), with their σ = 1/σ
        shortfall, previous, aim = 0.0, 0.0, 0.0
        for t in eachindex(price)
            aim += (1 + κ / σ) / β * shortfall - previous / β
            previous, shortfall = shortfall, aim - (price[t] + ϑ / κ * path.x[t])
            @test shortfall ≈ path.ζ[t] / κ atol = 1e-9
        end
    end
end

@testset "Discretion" begin
    for m in MODELS, r in REAL_RATES
        (; β, σ, κ, ϑ, α₁, α₂) = m
        path = discretion_path(m, r; periods = 20)
        @test model_error(m, path) < 1e-13
        @test complementary(path)
        @test ϑ * path.x + κ * path.π ≈ -path.ζ atol = 1e-15
        # In each period no other feasible output gap gives a lower loss, given the next period.
        for t in 1:19
            highest = (1 - α₁) * path.x[t+1] + (path.π[t+1] + path.r[t]) / σ
            period_loss(x) = (β * (1 - α₂) * path.π[t+1] + κ * x)^2 + ϑ * x^2
            @test all(period_loss(path.x[t]) <= period_loss(x) + 1e-18 for x in highest .- (0:0.0005:0.3))
        end
        @test loss(m, path) > loss(m, commitment_path(m, r))
    end
    # The recursion with the matrices A and B
    for m in MODELS
        (; A, B) = bound_matrices(m)
        path = discretion_path(m, known_fall())
        closed(t) = sum(A^k * B * -0.01 for k in 0:5-t)
        @test all([path.x[t+1], path.π[t+1]] ≈ closed(t) for t in 0:5)
    end
end

@testset "The example of Jung, Teranishi and Watanabe (2001, KIER Discussion Paper 525, section 5)" begin
    # The real rate falls by 10 percent a quarter and returns to 1.1 percent at the rate 0.5. The
    # last period with a zero interest rate is 3 under discretion and 5 under commitment.
    m = PerfectForesightModel(; σ = 0.157, κ = 0.024, ϑ = 0.048 / 16)
    r = [0.011 - 0.10 * 0.5^t for t in 0:60]
    @test findlast(discretion_path(m, r).binding) - 1 == 3
    @test findlast(commitment_path(m, r).binding) - 1 == 5
end

@testset "Galí's experiment at the baseline" begin
    m, r = PerfectForesightModel(), known_fall()
    d, c = discretion_path(m, r), commitment_path(m, r)
    @test findlast(c.binding) - 1 == 7
    @test 100c.x[1] ≈ -2.35 atol = 0.005
    @test 400c.π[1] ≈ -1.35 atol = 0.005
    @test 400c.i[9] ≈ 2.89 atol = 0.005
    @test 100d.x[1] ≈ -13.77 atol = 0.005
    @test 400d.π[1] ≈ -24.14 atol = 0.005
    @test loss(m, c) / loss(m, d) ≈ 0.018 atol = 0.0005
end

@testset "Galí's experiment at the baseline: the price level" begin
    m, r = PerfectForesightModel(), known_fall()
    d, c = discretion_path(m, r; periods = 16), commitment_path(m, r)
    # Its change is inflation, and it starts from zero in the period before the shock.
    for path in (d, c)
        @test diff([0; price_level(path)]) ≈ path.π atol = 1e-15
    end
    # Commitment: beyond the target in period 6, then back to it
    @test 100price_level_target(m, c) ≈ 1.37 atol = 0.005
    @test 100price_level(c)[7] ≈ 1.66 atol = 0.005
    @test argmax(price_level(c)) - 1 == 6
    @test price_level(c)[end] ≈ price_level_target(m, c) atol = 1e-8
    # Discretion: constant after the shock, which ends in period 5
    @test 100price_level(d)[6] ≈ -13.81 atol = 0.005
    @test all(==(price_level(d)[6]), price_level(d)[7:end])
end

end

end
