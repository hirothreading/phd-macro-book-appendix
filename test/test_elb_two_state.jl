# The two-state model at the effective lower bound under optimal policy: closed forms against the
# linear systems, the solutions against the model's equations and the central bank's incentives, and
# the model with a rule in the limit in which the rule becomes the targeting rule. Under commitment:
# the first-order conditions after every history, direct minimisation of the expected loss over
# state-contingent interest rates, a crisis of known length, and Eggertsson and Woodford (2003).

module TestELBTwoState

using Test, LinearAlgebra, Random

include(joinpath(@__DIR__, "..", "models", "elb_two_state", "commitment.jl"))    # includes model.jl

const MODELS = [TwoStateModel(), TwoStateModel(; σ = 0.5, κ = 0.05), TwoStateModel(; σ = 2.0, κ = 0.172),
                TwoStateModel(; σ = 1.0, κ = 0.1, β = 0.97, ϑ = 0.3)]
"The same model with some parameters changed."
modify(m::TwoStateModel; changes...) =
    TwoStateModel(; (f => getfield(m, f) for f in fieldnames(TwoStateModel))..., changes...)
normal_rate(m) = steady_state_rate(m)
regimes(m) = [s.regimes for s in discretion_solutions(m)]

"The largest error in the model's equations and the conditions of the central bank."
function largest_error(m, s)
    (; β, σ, κ, ϑ, α₁, α₂, p, q) = m
    r = [m.r_L, -log(β)]
    errors = map(1:2) do j
        to_low = j == 1 ? p : 1 - q
        Ex, Eπ = to_low * s.x[1] + (1 - to_low) * s.x[2], to_low * s.π[1] + (1 - to_low) * s.π[2]
        max(abs(s.x[j] - (1 - α₁) * Ex + (s.i[j] - Eπ - r[j]) / σ), abs(s.π[j] - β * (1 - α₂) * Eπ - κ * s.x[j]),
            abs(s.ζ[j] + ϑ * s.x[j] + κ * s.π[j]), abs(s.i[j] * s.ζ[j]), -min(s.i[j], 0), -min(s.ζ[j], 0))
    end
    return maximum(errors)
end

# Commitment. The outcomes on the tree of histories: vectors for the crisis (element t is period t-1)
# and matrices for the recovery (column n is a crisis of n periods, row j the j-th period after it).

const COMMITMENT_MODELS = [TwoStateModel(), TwoStateModel(; κ = 0.172, p = 0.6), TwoStateModel(; σ = 0.5, κ = 0.05, p = 0.8),
                           TwoStateModel(; σ = 0.5, κ = 0.172, p = 0.9), TwoStateModel(; σ = 1.0, κ = 0.1, β = 0.97, ϑ = 0.3, p = 0.7),
                           TwoStateModel(; α₁ = 0.1, α₂ = 0.05), TwoStateModel(; σ = 0.5, κ = 0.1, α₁ = 0.05, α₂ = 0.2, p = 0.7)]

"The largest error in the model's equations and the first-order conditions after every history."
function largest_error(plan::CommitmentPlan)
    (; m, continuation, low, recovery) = plan
    (; β, σ, κ, ϑ, α₁, α₂, r_L) = m
    function errors(now, before, Ex, Eπ, r)
        return (abs(now.x - (1 - α₁) * Ex + (now.i - Eπ - r) / σ), abs(now.π - β * (1 - α₂) * Eπ - κ * now.x),
                abs(now.π - now.ξ + (1 - α₂) * before.ξ - before.ζ / (β * σ)),
                abs(ϑ * now.x + κ * now.ξ + now.ζ - (1 - α₁) * before.ζ / β),
                abs(now.ζ * now.i), -min(now.ζ, 0), -min(now.i, 0))
    end
    at(path, t) = (; x = path.x[t], π = path.π[t], i = path.i[t], ξ = path.ξ[t], ζ = path.ζ[t])
    start, largest = (; ξ = 0.0, ζ = 0.0), 0.0
    for t in eachindex(continuation)
        c, after = continuation[t], recovery[t]
        x_low, π_low = c > 0 ? (low.x[t+1], low.π[t+1]) : (0.0, 0.0)
        Ex, Eπ = c * x_low + (1 - c) * after.x[1], c * π_low + (1 - c) * after.π[1]
        largest = max(largest, errors(at(low, t), t == 1 ? start : at(low, t - 1), Ex, Eπ, r_L)...)
        for j in 1:length(after.x)-1
            before = j == 1 ? at(low, t) : at(after, j - 1)
            largest = max(largest, errors(at(after, j), before, after.x[j+1], after.π[j+1], -log(β))...)
        end
    end
    return largest
end

"""
x and π on the tree for the interest rates `i_low` and `i_after`, solved backwards from the values
after the last row of `i_after`. `shock = 0` leaves out the real rates: the effect of the rates alone.
"""
function tree_outcomes(m, continuation, i_low, i_after, x_end, π_end; shock = 1)
    (; β, σ, κ, α₁, α₂) = m
    step(i, r, Ex, Eπ) = (x = (1 - α₁) * Ex - (i - Eπ - shock * r) / σ; (x, β * (1 - α₂) * Eπ + κ * x))
    x_low, π_low, x_after, π_after = zero(i_low), zero(i_low), zero(i_after), zero(i_after)
    for n in axes(i_after, 2)
        next = (x_end[n], π_end[n])
        for j in reverse(axes(i_after, 1))
            next = x_after[j, n], π_after[j, n] = step(i_after[j, n], -log(β), next...)
        end
    end
    next = (0.0, 0.0)
    for t in reverse(eachindex(i_low))
        c = continuation[t]
        next = x_low[t], π_low[t] = step(i_low[t], m.r_L, c * next[1] + (1 - c) * x_after[1, t], c * next[2] + (1 - c) * π_after[1, t])
    end
    return (; x_low, π_low, x_after, π_after)
end

"The probability times the discount factor of every history on the tree."
function tree_weights(m, continuation, J)
    S = length(continuation)
    reached = [prod(continuation[1:t-1]; init = 1.0) for t in 1:S]
    return m.β .^ (0:S-1) .* reached, [m.β^(n + j - 1) * reached[n] * (1 - continuation[n]) for j in 1:J, n in 1:S]
end

function tree_loss(m, continuation, o)
    w_low, w_after = tree_weights(m, continuation, size(o.x_after, 1))
    return (sum(@. w_low * (o.π_low^2 + m.ϑ * o.x_low^2)) + sum(@. w_after * (o.π_after^2 + m.ϑ * o.x_after^2))) / 2
end

"The plan on the tree with `J` periods after each recovery, and x and π in the period after those."
function on_tree(plan, J)
    after = [commitment_path(plan.m; ξ_prev = plan.low.ξ[n], ζ_prev = plan.low.ζ[n], periods = J + 1) for n in eachindex(plan.recovery)]
    table(name) = reduce(hcat, [path[name][1:J] for path in after])
    return (; i_after = table(:i), ζ_after = table(:ζ), x_after = table(:x), π_after = table(:π),
            x_end = [path.x[J+1] for path in after], π_end = [path.π[J+1] for path in after])
end

"Minimise |Ku + b|² over u ≥ 0 with the active-set method of Lawson and Hanson."
function nonnegative_least_squares(K, b)
    u, free = zeros(size(K, 2)), falses(size(K, 2))
    scale = norm(K' * b, Inf)
    for _ in 1:2000
        gradient = -K' * (K * u + b)
        gradient[free] .= -Inf
        maximum(gradient) < 1e-12 * scale && return u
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

@testset "Two-state model at the effective lower bound" begin

@testset "Every solution satisfies the equations and the conditions of discretion" begin
    for m in MODELS, p in (0.3, 0.7, 0.9), q in (0.8, 0.98, 1), r_L in (-0.01, -0.001, 0.004), α in (0, 0.1)
        for s in discretion_solutions(modify(m; p, q, r_L, α₁ = α, α₂ = α / 2))
            @test largest_error(modify(m; p, q, r_L, α₁ = α, α₂ = α / 2), s) < 1e-11
        end
    end
end

@testset "No profitable change of the interest rate for one period" begin
    # Expectations are given, so a change of i moves the output gap by -1/σ and inflation by -κ/σ.
    for m in MODELS, p in (0.3, 0.6), q in (0.98, 1)
        mm = modify(m; p, q)
        for s in discretion_solutions(mm), j in 1:2, Δi in (-0.01, -1e-4, 1e-4, 0.01)
            s.i[j] + Δi >= 0 || continue
            x, π = s.x[j] - Δi / mm.σ, s.π[j] - mm.κ * Δi / mm.σ
            @test π^2 + mm.ϑ * x^2 > s.π[j]^2 + mm.ϑ * s.x[j]^2
        end
    end
end

@testset "Absorbing normal state: closed forms and existence" begin
    for m in MODELS, p in (0.2, 0.5, 0.65, 0.9, 0.97), r_L in (-0.01, -0.001)
        mm = modify(m; p, r_L)
        (; β, σ, κ, ϑ) = mm
        θ, D, ρ = slope_ratio(mm), (1 - p) * (1 - β * p) - p * κ / σ, normal_rate(mm)
        @test D ≈ p * κ / σ * (θ - 1)
        @test (existence_ratio(mm) > 0) == (θ > 1)
        @test regimes(mm) == (θ > 1 ? ["(ZIR, PIR)", "(ZIR, ZIR)"] : [])
        # The solution that returns to the target, whether or not its multiplier has the right sign.
        s = discretion_candidate(mm, [false, true])
        @test s.π ≈ [κ * r_L / (σ * D), 0] atol = 1e-12
        @test s.x ≈ [(1 - β * p) * r_L / (σ * D), 0] atol = 1e-12
        @test s.ζ[1] ≈ -(κ^2 + ϑ * (1 - β * p)) * r_L / (σ * D)
        @test s.loss[1] ≈ (s.π[1]^2 + ϑ * s.x[1]^2) / (2 * (1 - β * p))
        θ > 1 || @test s.x[1] > 0 && s.π[1] > 0 && s.ζ[1] < 0
        # The permanent trap.
        s = discretion_candidate(mm, [false, false])
        @test s.π ≈ [-ρ + κ * (r_L - ρ) / (σ * D), -ρ]
        @test s.x ≈ -(1 - β) * ρ / κ .+ [(1 - β * p) * (r_L - ρ) / (σ * D), 0]
        # Policy at its optimum in both states gives i_L = r_L < 0.
        @test discretion_candidate(mm, [true, true]).i ≈ [r_L, ρ]
        @test discretion_candidate(mm, [true, false]).i[1] < 0
    end
end

@testset "Recurrent low state: closed forms and existence" begin
    for m in MODELS, p in 0.05:0.1:0.95, q in 0.05:0.1:0.95, r_L in (-0.01, -0.001)
        mm = modify(m; p, q, r_L)
        Ψ, ρ, limit = existence_ratio(mm), normal_rate(mm), lowest_real_rate(mm)
        @test Ψ > -1
        @test regimes(mm) == (r_L > limit ? ["(ZIR, PIR)", "(ZIR, ZIR)"] : [])
        # No solution when the average real rate is negative.
        (1 - q) * r_L + (1 - p) * ρ < 0 && @test isempty(regimes(mm))
        r_L > limit || continue
        s = discretion(mm)
        h₁ = mm.κ + mm.ϑ * (1 - mm.β) / mm.κ
        gap = Ψ * (1 - p) - (1 - q)
        @test s.ζ[1] ≈ -r_L * h₁ * (2 - p - q) / gap
        @test s.i[2] ≈ ρ + (1 + Ψ) * (1 - q) * r_L / gap atol = 1e-12
        # The deflationary bias in the normal state.
        @test s.π[2] < 0 < s.x[2] && s.i[2] < ρ
    end
end

@testset "The condition of Nakata and Schmidt" begin
    # Proposition 1 of FEDS 2014-105 with the cutoffs (A.27) and (A.35). They write σ for our 1/σ,
    # λ for ϑ, p_L for p and p_H for 1-q. The formulas are compared where φ₀ > 0, as their proof assumes.
    function cutoffs(m)
        (; β, κ, ϑ, p, q, r_L) = m
        s, Γ, ratio, p_H = κ / m.σ, κ^2 + ϑ * (1 - β), normal_rate(m) / r_L, 1 - q
        q₀, q₁, q₂ = β * ϑ * p_H - Γ * (1 + β * p_H) / s, Γ * ((1 + β + β * p_H) / s + 1), -Γ * β / s
        φ₀ = -((1 - p) / s * (1 - β * p) - p) * ratio
        φ₁ = -((1 - β * p) + (1 - p) * β * ratio) / s - (κ^2 + (1 - β * ratio) * ϑ) / Γ
        φ₂ = -β / s
        φ₀ > 0 || return nothing
        return ((-q₁ + sqrt(q₁^2 - 4 * q₂ * q₀)) / (2 * q₂), (-φ₁ - sqrt(φ₁^2 - 4 * φ₀ * φ₂)) / (2 * φ₂))
    end
    compared = 0
    for m in MODELS, p in 0.05:0.1:0.95, q in 0.05:0.1:0.95, r_L in (-0.01, -0.001)
        mm = modify(m; p, q, r_L)
        limits = cutoffs(mm)
        isnothing(limits) && continue
        compared += 1
        @test (p < limits[1] && 1 - q < limits[2]) == (r_L > lowest_real_rate(mm))
    end
    @test compared > 300
end

@testset "The limit of a rule" begin
    # The rule i = max(0, ρ + ϕ(π + ϑx/κ)) becomes the targeting rule as ϕ grows.
    for m in MODELS, p in (0.3, 0.6, 0.95), q in (0.9, 0.99, 1), r_L in (-0.004, 0.003, 0.009)
        mm = modify(m; p, q, r_L)
        ϕ = 1e8
        rule = NewKeynesianModel(; mm.β, mm.σ, mm.κ, ϕ_π = ϕ, ϕ_y = ϕ * mm.ϑ / mm.κ)
        by_rule = msv_solutions(rule, transition_matrix(mm), real_rates(mm))
        optimal = discretion_solutions(mm)
        @test [s.regimes for s in by_rule] == [s.regimes for s in optimal]
        for (a, b) in zip(by_rule, optimal)
            @test a.π ≈ b.π atol = 1e-6
            @test a.x ≈ b.x atol = 1e-4
        end
    end
    # The trap is the same under a rule, for any response of the interest rate.
    rule = NewKeynesianModel(; σ = 2.0, κ = 0.02)
    m = TwoStateModel()
    s = only(filter(s -> s.regimes == "(ZIR, PIR)", msv_solutions(rule, transition_matrix(m), real_rates(m))))
    @test s.π ≈ discretion(m).π
    @test s.x ≈ discretion(m).x
end

@testset "Discounting can remove the permanent trap" begin
    @test regimes(TwoStateModel(; α₁ = 0.05, α₂ = 0.05)) == ["(ZIR, PIR)", "(ZIR, ZIR)"]
    @test regimes(TwoStateModel(; α₁ = 0.1, α₂ = 0.1)) == ["(ZIR, PIR)"]
    @test_throws ErrorException lowest_real_rate(TwoStateModel(; α₁ = 0.1))
end

@testset "The calibration of Eggertsson and Woodford (2003)" begin
    # "A 14 percent output gap and 10 percent annual deflation" (p. 172).
    m = TwoStateModel()
    s = discretion(m)
    @test 100 * s.x[1] ≈ -14.34 atol = 0.005
    @test 400 * s.π[1] ≈ -10.53 atol = 0.005
    @test slope_ratio(m) ≈ 1.211 atol = 5e-4
    @test expected_duration(m) ≈ 10
    path = realised_path(m, s, 3; periods = 5)
    @test path.x == s.x[[1, 1, 1, 2, 2]]
    @test path.i ≈ [0, 0, 0, normal_rate(m), normal_rate(m)]
    @test path.r == [-0.005, -0.005, -0.005, normal_rate(m), normal_rate(m)]
end

@testset "Commitment: conditions after every history" begin
    for m in COMMITMENT_MODELS, r_L in (-0.02, -0.005, -0.001)
        plan = commitment_plan(modify(m; r_L); final_date = 60)
        @test largest_error(plan) < 1e-12
    end
    @test largest_error(commitment_plan(TwoStateModel())) < 1e-12
    # A crisis whose probability of going on changes over time.
    @test largest_error(commitment_plan(TwoStateModel(); continuation = [0.9, 0.2, 1, 0.5, 0.95, 0])) < 1e-12
    @test_throws ErrorException commitment_plan(TwoStateModel(; q = 0.99))
    @test_throws ErrorException commitment_plan(TwoStateModel(); continuation = [0.9, 0.9])
end

@testset "Commitment: direct minimisation of the expected loss" begin
    # Least squares over the rates after every history, with no first-order condition or multiplier. x
    # and π are zero J periods after the recovery, when what is left of them in the optimum is negligible.
    S = 5
    for m in COMMITMENT_MODELS
        # Long enough for ξ to die out, but no longer: the effects of late rates grow with the horizon.
        J = min(32, ceil(Int, 5 + log(1e-7) / log(stable_root(m))))
        continuation = [fill(m.p, S - 1); 0.0]
        plan, zeros_end = commitment_plan(m; continuation), zeros(S)
        w_low, w_after = tree_weights(m, continuation, J)
        function stacked(rates; shock)
            o = tree_outcomes(m, continuation, rates[1:S], reshape(rates[S+1:end], J, S), zeros_end, zeros_end; shock)
            return [sqrt.(w_low) .* o.π_low; sqrt.(m.ϑ * w_low) .* o.x_low; vec(sqrt.(w_after) .* o.π_after); vec(sqrt.(m.ϑ * w_after) .* o.x_after)]
        end
        unit(k) = [float(k == l) for l in 1:S*(J+1)]
        K = reduce(hcat, [stacked(unit(k); shock = 0) for k in 1:S*(J+1)])
        lengths = norm.(eachcol(K))        # rates far in the future have the largest effects
        rates = nonnegative_least_squares(K ./ lengths', stacked(zeros(S * (J + 1)); shock = 1)) ./ lengths
        o = tree_outcomes(m, continuation, rates[1:S], reshape(rates[S+1:end], J, S), zeros_end, zeros_end)
        direct, solver = (; o..., i_after = reshape(rates[S+1:end], J, S)), on_tree(plan, J)
        @test maximum(abs, rates[1:S] - plan.low.i) < 1e-6
        @test maximum(abs, o.x_low - plan.low.x) < 1e-6
        @test maximum(abs, o.π_low - plan.low.π) < 1e-6
        for name in (:i_after, :x_after, :π_after)
            @test maximum(abs, direct[name][1:8, :] - solver[name][1:8, :]) < 1e-6
        end
    end
end

@testset "Commitment: no feasible change of the rates lowers the expected loss" begin
    # For a feasible change (Δx, Δπ) that leads to the rates i, the loss rises by exactly
    # E Σ βᵗ (Δπ² + ϑΔx²)/2 + E Σ βᵗ ζₜiₜ/σ, which is never negative.
    rng = MersenneTwister(14)
    S, J = 12, 15
    for m in COMMITMENT_MODELS
        plan = commitment_plan(m; final_date = S)
        tree = on_tree(plan, J)
        w_low, w_after = tree_weights(m, plan.continuation, J)
        outcomes(i_low, i_after) = tree_outcomes(m, plan.continuation, i_low, i_after, tree.x_end, tree.π_end)
        optimum = outcomes(plan.low.i, tree.i_after)
        @test optimum.x_low ≈ plan.low.x atol = 1e-10
        lowest = tree_loss(m, plan.continuation, optimum)
        for size in (1e-4, 1e-3, 1e-2), _ in 1:50
            changed(i) = max.(0, i + size * randn(rng, Base.size(i)) .* (rand(rng, Base.size(i)...) .< 0.2))
            i_low, i_after = changed(plan.low.i), changed(tree.i_after)
            o = outcomes(i_low, i_after)
            change = tree_loss(m, plan.continuation, o) - lowest
            difference = map(-, o, optimum)
            exact = tree_loss(m, plan.continuation, difference) +
                    (sum(w_low .* plan.low.ζ .* i_low) + sum(w_after .* tree.ζ_after .* i_after)) / m.σ
            @test change >= 0
            @test change ≈ exact rtol = 1e-6 atol = 1e-15
        end
    end
end

@testset "Commitment: only one guess of the binding periods passes" begin
    # Every combination of a binding or slack bound in each period of the crisis and of 0 to 4 more
    # binding periods after each date of recovery.
    S, passes = 3, >=(-1e-13)
    for m in (TwoStateModel(), TwoStateModel(; σ = 0.5, κ = 0.05, p = 0.8, r_L = -0.01), TwoStateModel(; α₁ = 0.1, α₂ = 0.05))
        continuation = [fill(m.p, S - 1); 0.0]
        responses = [recovery_response(m, trues(k)) for k in 0:4]
        passing = []
        for binding in Iterators.product(fill((true, false), S)...), k in Iterators.product(fill(0:4, S)...)
            low = crisis_given_binding(m, continuation, collect(binding), [responses[j+1] for j in k])
            all(passes, low.ζ) && all(passes, low.i) || continue
            after = [path_given_binding(m, Float64[], [trues(k[n]); falses(20)]; ξ_prev = low.ξ[n], ζ_prev = low.ζ[n]) for n in 1:S]
            all(path -> all(passes, path.ζ) && all(passes, path.i), after) && push!(passing, (all(binding), collect(k)))
        end
        @test passing == [(true, extra_periods(commitment_plan(m; continuation)))]
    end
end

@testset "Commitment: the bound does not matter if the real rate stays positive" begin
    for r_L in (0.002, 0.008)
        plan = commitment_plan(TwoStateModel(; r_L); final_date = 50)
        @test all(iszero, plan.low.ζ) && all(iszero, extra_periods(plan))
        @test plan.low.i ≈ fill(r_L, 50)
        @test expected_loss(plan) < 1e-30
    end
end

@testset "Commitment: a crisis of known length" begin
    for m in COMMITMENT_MODELS, crisis in (1, 6)
        plan = commitment_plan(m; continuation = [ones(crisis - 1); 0.0])
        known = commitment_path(m, fill(m.r_L, crisis); periods = 40)
        path = realised_path(plan, crisis; periods = 40)
        for name in (:x, :π, :i, :ξ, :ζ)
            @test path[name] ≈ known[name][1:40] atol = 1e-11
        end
        @test expected_loss(plan) ≈ loss(m, known)
    end
end

@testset "Commitment: the same recursion without promises is discretion" begin
    # If the central bank takes the next period as given and inherits nothing, each step of the backward
    # recursion is the problem under discretion. With a final date the result is a finite sum.
    for m in (TwoStateModel(), TwoStateModel(; σ = 0.5, κ = 0.05, p = 0.7), TwoStateModel(; α₁ = 0.05, α₂ = 0.05))
        (; A, B) = bound_matrices(m)
        Z = zeros(2)
        for S in 1:3000
            Z = crisis_response(m, [zeros(2, 2) (S == 1 ? 0 : m.p) * Z], true)[1:2, 3]
            S in (1, 7, 40) && @test Z ≈ sum((m.p * A)^k for k in 0:S-1) * B * m.r_L
        end
        @test Z ≈ [discretion(m).x[1], discretion(m).π[1]]
    end
end

@testset "Commitment: the final date does not matter" begin
    for m in COMMITMENT_MODELS
        plan, longer = commitment_plan(m), commitment_plan(m; final_date = 600)
        @test plan.low.x[1:100] ≈ longer.low.x[1:100] atol = 1e-12
        @test extra_periods(plan)[1:100] == extra_periods(longer)[1:100]
        @test expected_loss(plan) ≈ expected_loss(longer)
        # In a crisis that goes on for ever the multipliers settle, and inflation is ζ/(βσ) without discounting.
        m.α₁ == m.α₂ == 0 || continue
        @test plan.low.π[200] ≈ plan.low.ζ[200] / (m.β * m.σ) rtol = 1e-6
        @test m.ϑ * plan.low.x[200] ≈ -m.κ * plan.low.ξ[200] + (1 - m.β) / m.β * plan.low.ζ[200] rtol = 1e-6
    end
end

@testset "Commitment: the price level and its target" begin
    for m in COMMITMENT_MODELS[1:5], crisis in (1, 4, 12)
        (; β, σ, κ, ϑ) = m
        path = realised_path(commitment_plan(m), crisis; periods = crisis + 80)
        price = cumsum(path.π)
        @test price ≈ path.ξ + [0; cumsum(path.ζ[1:end-1])] / (β * σ) atol = 1e-12
        @test price[end] ≈ sum(path.ζ) / (β * σ) atol = 1e-8
        # The targeting rule of Eggertsson and Woodford (2003, equations 32 to 34): the target pₜ* starts at
        # p₋₁ and rises with the shortfalls Δₜ, and Δₜ is the multiplier on the bound over κ.
        shortfall = path.ζ / κ
        target = price + ϑ / κ * path.x + shortfall
        @test target[1] ≈ 0 atol = 1e-12
        @test diff(target) ≈ (1 + κ / σ) / β * shortfall[1:end-1] - [0; shortfall[1:end-2]] / β atol = 1e-12
    end
end

@testset "Commitment: numbers of the chapter" begin
    m = TwoStateModel()
    plan = commitment_plan(m)
    @test extra_periods(plan)[1:20] == [1, 2, 2, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 5, 5]
    path = realised_path(plan, 10; periods = 25)
    @test 100 * path.x[[1, 10, 11, 16]] ≈ [-0.734, -0.320, 1.997, -0.347] atol = 6e-4
    @test 400 * path.π[[1, 10, 11, 16]] ≈ [-0.097, 0.063, 0.312, -0.080] atol = 1e-3
    @test 400 * path.i[14:17] ≈ [0, 1.337, 4.914, 4.609] atol = 6e-4
    @test expected_loss(plan) / discretion(m).loss[1] ≈ 3.31e-4 atol = 1e-6
    # A solution exists under commitment also where θ < 1 and there is none under discretion.
    @test isempty(discretion_solutions(TwoStateModel(; p = 0.95)))
    @test largest_error(commitment_plan(TwoStateModel(; p = 0.95))) < 1e-12
    # Discounting shortens the stay at the bound.
    @test extra_periods(commitment_plan(TwoStateModel(; α₁ = 0.2, α₂ = 0.2)))[[1, 5, 10, 20]] == [1, 3, 3, 4]
end

@testset "Commitment: Eggertsson and Woodford (2003)" begin
    # Five more quarters at zero after a crisis of fifteen (p. 179), and a loss of 0.036 percent of the
    # loss under discretion (p. 186). The paper does not print the weight of the output gap.
    for ϑ in (0.0025, 0.0026)
        m = TwoStateModel(; ϑ)
        plan = commitment_plan(m)
        @test extra_periods(plan)[15] == 5
        @test round(100 * expected_loss(plan) / discretion(m).loss[1]; digits = 3) == 0.036
    end
end

end

end
