# The real business cycle model with a time-varying risk of disaster: calibration, global solution,
# asset prices and impulse responses.
#
# Lower-case variables are divided by productivity z, as in the chapter: k = K/z, c = C/z,
# i = I/z. κ = (1-δ)k + i is the capital that will be there tomorrow if there is no disaster,
# before dividing by the growth of z.

using LinearAlgebra

include("spline.jl")

"Parameters, with the benchmark values of the January 2010 draft of Gourio (2012), Table 1."
@kwdef struct DisasterParameters
    α::Float64 = 0.34        # capital share
    δ::Float64 = 0.02        # depreciation rate
    υ::Float64 = 0.3         # share of consumption in the utility index
    β::Float64 = 0.993       # discount factor
    μ::Float64 = 0.0025      # trend growth of TFP
    γ::Float64 = 0.01        # standard deviation of the normal TFP shock
    ρ::Float64 = 0.5         # inverse of the intertemporal elasticity of substitution
    σ::Float64 = 6.0         # risk aversion over the bundle of consumption and leisure
    b_tfp::Float64 = 0.43    # share of TFP lost in a disaster
    b_k::Float64 = 0.43      # share of capital lost in a disaster
    p̄::Float64 = 0.00425     # long-run average of the disaster probability
    ρ_p::Float64 = 0.96      # persistence of ln p
    sd_p::Float64 = 1.5      # unconditional standard deviation of ln p; 0 makes p constant
    n_p::Int = 9             # states of the Markov chain for ln p
    λ::Float64 = 2.5         # leverage: the levered claim pays C^λ
    bond_loss::Float64 = 0.172    # q(1-r), the expected loss of government bonds in a disaster
end

"The discount factor β* of Proposition 1, for the disaster probability `p`."
function equivalent_discount_factor(m::DisasterParameters, p = m.p̄)
    (; β, υ, ρ, σ, b_tfp) = m
    return β * (1 - p + p * (1 - b_tfp)^(υ * (1 - σ)))^((1 - ρ) / (1 - σ))
end

"""
    rouwenhorst(n, persistence, sd) -> (states, Q)

The Markov chain with `n` evenly spaced states that has the persistence and the unconditional
standard deviation of an AR(1) process with mean zero (Rouwenhorst, 1995). `Q[i, j]` is the
probability of moving from state i to state j.
"""
function rouwenhorst(n, persistence, sd)
    q = (1 + persistence) / 2
    Q = [q 1-q; 1-q q]
    for size in 3:n
        old = Q
        Q = zeros(size, size)
        Q[1:end-1, 1:end-1] += q * old
        Q[1:end-1, 2:end] += (1 - q) * old
        Q[2:end, 1:end-1] += (1 - q) * old
        Q[2:end, 2:end] += q * old
        Q[2:end-1, :] ./= 2
    end
    return range(-1, 1; length = n) * sqrt(n - 1) * sd, Q
end

"Nodes and weights of the Gauss-Hermite rule for a standard normal variable."
function normal_quadrature(n)
    nodes, vectors = eigen(SymTridiagonal(zeros(n), sqrt.(1:n-1)))
    return nodes, vectors[1, :] .^ 2
end

"The probabilities of the states in the long run: the π with π = Q′π and elements that add to 1."
function stationary_distribution(Q)
    n = size(Q, 1)
    return [Q' - I; ones(1, n)] \ [zeros(n); 1]
end

"""
The Markov chain of p. The states of ln p are those of an AR(1) process, moved by a constant so
that the average of p, not of ln p, is `p̄`.
"""
function disaster_probability(m::DisasterParameters)
    m.sd_p == 0 && return [m.p̄], ones(1, 1)
    x, Q = rouwenhorst(m.n_p, m.ρ_p, m.sd_p)
    p = m.p̄ * exp.(x) / dot(stationary_distribution(Q), exp.(x))
    maximum(p) < 1 || error("The highest disaster probability is above 1.")
    return p, Q
end

"The grid of ln k, the Markov chain of p, and the values and weights of the normal shock."
struct Grid
    ln_k::StepRangeLen{Float64,Base.TwicePrecision{Float64},Base.TwicePrecision{Float64},Int}
    p::Vector{Float64}
    Q::Matrix{Float64}
    ε::Vector{Float64}
    weight::Vector{Float64}
end

function Grid(m::DisasterParameters; spacing, n_ε, lowest, highest)
    k̄ = steady_state(m).k
    ln_k = range(log(lowest * k̄), log(highest * k̄);
                 length = ceil(Int, log(highest / lowest) / spacing) + 1)
    return Grid(ln_k, disaster_probability(m)..., normal_quadrature(n_ε)...)
end

# Within the period --------------------------------------------------------------------------

"Consumption from the labour supply condition, (1-υ)/υ · c/(1-N) = (1-α)(k/N)^α."
consumption(m, k, N) = m.υ / (1 - m.υ) * (1 - m.α) * (k / N)^m.α * (1 - N)

output(m, k, N) = k^m.α * N^(1 - m.α)
investment(m, k, N) = output(m, k, N) - consumption(m, k, N)

"Hours when investment is zero. They do not depend on capital."
function hours_without_investment(m)
    ratio = m.υ / (1 - m.υ) * (1 - m.α)
    return ratio / (1 + ratio)
end

utility(m, c, N) = c^m.υ * (1 - N)^(1 - m.υ)

"The derivative of u(c, N)^(1-ρ)/(1-ρ) with respect to consumption."
marginal_utility(m, c, N) = m.υ * c^(m.υ * (1 - m.ρ) - 1) * (1 - N)^((1 - m.υ) * (1 - m.ρ))

"""
The balanced growth path of the model without shocks and disasters. The return on capital R̄
satisfies β e^(μ(υ(1-ρ)-1)) R̄ = 1.
"""
function steady_state(m::DisasterParameters)
    (; α, δ, υ, β, μ, ρ) = m
    R = exp(μ * (1 - υ * (1 - ρ))) / β
    k_N = (α / (R - 1 + δ))^(1 / (1 - α))
    # Hours: c + i = y, with c from the labour supply condition and i = (e^μ - 1 + δ)k.
    wage_term = υ / (1 - υ) * (1 - α) * k_N^α
    N = wage_term / (wage_term + k_N^α - (exp(μ) - 1 + δ) * k_N)
    k = k_N * N
    return (; R, k, N, c = consumption(m, k, N), i = investment(m, k, N), y = output(m, k, N))
end

# Expectations -------------------------------------------------------------------------------

"ln(z′/z), given the normal shock and whether there is a disaster."
growth(m, ε, disaster) = m.μ + m.γ * ε + (disaster ? log(1 - m.b_tfp) : 0.0)

"ln k′, given ln κ, the normal shock and whether there is a disaster."
next_capital(m, ln_κ, ε, disaster) =
    ln_κ + (disaster ? log(1 - m.b_k) : 0.0) - growth(m, ε, disaster)

"""
    expected(m, grid, X, power, ln_κ; in_disaster = 1.0)

E[(z′/z)^power X(k′, p′)] for each current p, a column, and capital `ln_κ[row, column]`. `X` is
a matrix with the positive values of X at the points of the grid. In a disaster, X is
multiplied by `in_disaster`.
"""
function expected(m, grid, X, power, ln_κ; in_disaster = 1.0)
    # First over p′ at each point of the grid, then over the two shocks that move k′.
    over_p = X * grid.Q'
    result = zeros(size(ln_κ))
    for j in axes(result, 2)
        between = cubic_spline(grid.ln_k, log.(@view over_p[:, j]))
        for (ε, weight) in zip(grid.ε, grid.weight), disaster in (false, true)
            probability = weight * (disaster ? grid.p[j] : 1 - grid.p[j])
            probability == 0 && continue
            factor = probability * exp(power * growth(m, ε, disaster)) *
                     (disaster ? in_disaster : 1.0)
            for row in axes(result, 1)
                result[row, j] += factor * exp(between(next_capital(m, ln_κ[row, j], ε, disaster)))
            end
        end
    end
    return result
end

"The certainty equivalent of tomorrow's value, (E[((z′/z)^υ v(k′, p′))^(1-σ)])^(1/(1-σ))."
certainty_equivalent(m, grid, v, ln_κ) =
    expected(m, grid, v .^ (1 - m.σ), m.υ * (1 - m.σ), ln_κ) .^ (1 / (1 - m.σ))

# Solution -----------------------------------------------------------------------------------

"""
    solve(m::DisasterParameters; ...) -> solution

Value function iteration on V(K, z, p) = z^υ v(k, p), with

    v(k, p)^(1-ρ) = max over i ≥ 0 and N of u(c, N)^(1-ρ) + β CE(κ, p)^(1-ρ).

`g` of the chapter is v^(1-ρ). Working with v makes the problem a maximisation for every ρ.
Hours N determine c and i through the labour supply condition, so N is the only choice. It is
not restricted to a grid: it solves the first-order condition of investment, or i = 0. Between
the points of the grid, cubic splines in ln k give the expectations. After each update of the
choice, `sweeps` updates of the value keep the choice fixed.

The grid for capital runs from `lowest` to `highest` times the steady state without risk, and
its points are `spacing` apart in ln k. If disasters destroy more TFP than capital, a series of
disasters makes K/z very high, and such states matter for the value of capital. The grid is
then much longer. The solution has the grid and, at each point, v, N, c, i and ln κ.
"""
function solve(m::DisasterParameters; spacing = 0.0185, n_ε = 5, lowest = 0.05,
               highest = m.b_tfp > m.b_k ? 200.0 : 6.0, sweeps = 50, tolerance = 1e-9,
               max_iterations = 2000)
    grid = Grid(m; spacing, n_ε, lowest, highest)
    k = exp.(grid.ln_k)
    on_grid = repeat(collect(grid.ln_k), 1, length(grid.p))
    steady = steady_state(m)
    # Start from the value of consuming steady-state utility for ever, scaled by capital.
    v = (utility(m, steady.c, steady.N) / (1 - m.β)^(1 / (1 - m.ρ))) .*
        exp.(m.υ * m.α * (on_grid .- log(steady.k)))

    for _ in 1:max_iterations
        ce = certainty_equivalent(m, grid, v, on_grid)
        N = similar(v)
        for j in axes(v, 2)
            ln_ce = cubic_spline(grid.ln_k, log.(@view ce[:, j]))
            for row in axes(v, 1)
                N[row, j] = choose_hours(m, k[row], ln_ce)
            end
        end
        c, i = consumption.(Ref(m), k, N), investment.(Ref(m), k, N)
        ln_κ = log.((1 - m.δ) .* k .+ i)

        flow = utility.(Ref(m), c, N) .^ (1 - m.ρ)
        change = 0.0
        for sweep in 1:sweeps
            v_new = (flow .+ m.β .* certainty_equivalent(m, grid, v, ln_κ) .^ (1 - m.ρ)) .^
                    (1 / (1 - m.ρ))
            sweep == 1 && (change = maximum(abs, log.(v_new ./ v)))
            v = v_new
        end
        change < tolerance && return (; m, grid, v, N, c, i, ln_κ)
    end
    error("The value function did not converge in $max_iterations iterations.")
end

"""
Hours at capital `k`. If investment is positive, the marginal utility of consumption equals the
discounted marginal value of capital, β CE^(-ρ) ∂CE/∂κ. The difference rises with hours.
"""
function choose_hours(m, k, ln_ce)
    function difference(N)
        κ = (1 - m.δ) * k + investment(m, k, N)
        ln_κ = log(κ)
        value_of_capital = m.β * exp((1 - m.ρ) * ln_ce(ln_κ)) * slope(ln_ce, ln_κ) / κ
        return marginal_utility(m, consumption(m, k, N), N) - value_of_capital
    end
    low, high = hours_without_investment(m), 1 - 1e-6
    difference(low) >= 0 && return low
    while high - low > 1e-13
        middle = (low + high) / 2
        difference(middle) > 0 ? (high = middle) : (low = middle)
    end
    return (low + high) / 2
end

# Asset prices -------------------------------------------------------------------------------

"""
    price(solution, payoff, power; in_disaster = 1.0, long_lived = false)

The price today, divided by z^power, of tomorrow's payoff z′^power · payoff(k′, p′), where
`payoff` is a matrix on the grid. In a disaster the payoff is multiplied by `in_disaster`.
`long_lived` prices the claim to the payoff in every future period. In the stochastic discount
factor, tomorrow's state enters through z′^(υ(1-σ)-1) and the matrix `state_price`; the rest
is known today.
"""
function price(solution, payoff, power; in_disaster = 1.0, long_lived = false,
               tolerance = 1e-10, max_iterations = 20_000)
    (; m, grid, v, N, c, ln_κ) = solution
    marginal = marginal_utility.(Ref(m), c, N)
    state_price = marginal .* v .^ (m.ρ - m.σ)
    today = m.β ./ (marginal .* certainty_equivalent(m, grid, v, ln_κ) .^ (m.ρ - m.σ))
    value(X) = today .* expected(m, grid, state_price .* X, m.υ * (1 - m.σ) - 1 + power, ln_κ;
                                 in_disaster)
    long_lived || return value(payoff)

    claim = exp.(ln_κ)      # the price of equity when investment is positive
    for _ in 1:max_iterations
        claim_new = value(payoff .+ claim)
        change = maximum(abs, log.(claim_new ./ claim))
        claim = claim_new
        change < tolerance && return claim
    end
    error("The price did not converge in $max_iterations iterations.")
end

"What the firm pays its owners, D = Y - wN - I = αY - I, relative to z."
dividend(m, k, N) = m.α * output(m, k, N) - investment(m, k, N)

"""
Prices of the risk-free bond, of the government bond, of equity (relative to z) and of the
levered claim to consumption, which pays C^λ (relative to z^λ).
"""
function asset_prices(solution)
    (; m, grid, c, N) = solution
    one_period = ones(size(c))
    return (; risk_free = price(solution, one_period, 0),
            government_bond = price(solution, one_period, 0; in_disaster = 1 - m.bond_loss),
            equity = price(solution, dividend.(Ref(m), exp.(grid.ln_k), N), 1; long_lived = true),
            levered = price(solution, c .^ m.λ, m.λ; long_lived = true))
end

# Paths --------------------------------------------------------------------------------------

"""
X as a function of ln k and ln p, given its values on the grid. Between the states of the
Markov chain it is a cubic spline in ln p.
"""
function between(grid, X)
    in_k = [cubic_spline(grid.ln_k, column) for column in eachcol(X)]
    length(grid.p) == 1 && return (ln_k, ln_p) -> only(in_k)(ln_k)
    ln_states = range(log(grid.p[1]), log(grid.p[end]); length = length(grid.p))
    return (ln_k, ln_p) -> cubic_spline(ln_states, [s(ln_k) for s in in_k])(ln_p)
end

"""
    path(solution, prices; ε, disaster, p)

Quantities and returns when the shocks turn out to be `ε` and `disaster` and the probability of
a disaster in the next period is `p`: three vectors, one element per period. Households do not
know them in advance. The economy starts at `resting_capital`.

Capital letters are levels, with z = 1 before the first period. Capital is the stock at the
start of the period, after a disaster. The returns are in percent, and the return of period t
is earned between t-1 and t. In the first period they are missing (NaN).
"""
function path(solution, prices; ε, disaster, p)
    (; m, grid) = solution
    hours = between(grid, solution.N)
    ln_price = map(X -> between(grid, log.(X)), prices)
    quantities = (:Y, :C, :I, :N, :K, :z)
    result = NamedTuple(name => fill(NaN, length(ε)) for name in (quantities..., keys(prices)...))

    z, ln_k = 1.0, resting_capital(solution)
    before = nothing        # the prices of the period before
    for t in eachindex(ε)
        g = growth(m, ε[t], disaster[t])
        t > 1 && (ln_k = next_capital(m, ln_k, ε[t], disaster[t]))      # from ln κ to ln k
        z *= exp(g)
        k, ln_p = exp(ln_k), log(p[t])
        N = max(hours(ln_k, ln_p), hours_without_investment(m))
        c, i = consumption(m, k, N), investment(m, k, N)
        for (name, value) in zip(quantities, (z * output(m, k, N), z * c, z * i, N, z * k, z))
            result[name][t] = value
        end

        now = map(ln_X -> exp(ln_X(ln_k, ln_p)), ln_price)
        if t > 1
            gross = (; risk_free = 1 / before.risk_free,
                     government_bond = (disaster[t] ? 1 - m.bond_loss : 1) / before.government_bond,
                     equity = exp(g) * (now.equity + dividend(m, k, N)) / before.equity,
                     levered = exp(m.λ * g) * (now.levered + c^m.λ) / before.levered)
            for name in keys(gross)
                result[name][t] = 100 * (gross[name] - 1)
            end
        end
        before = now
        ln_k = log((1 - m.δ) * k + i)
    end
    return result
end

"""
ln k in the period in which the economy comes to rest when p stays at its long-run
average and there are no shocks. Households still expect shocks and disasters.
"""
function resting_capital(solution)
    (; m, grid) = solution
    hours = between(grid, solution.N)
    ln_k = log(steady_state(m).k)
    for _ in 1:10_000
        k = exp(ln_k)
        ln_κ = log((1 - m.δ) * k + investment(m, k, hours(ln_k, log(m.p̄))))
        ln_k_new = next_capital(m, ln_κ, 0.0, false)
        abs(ln_k_new - ln_k) < 1e-13 && return ln_k_new
        ln_k = ln_k_new
    end
    error("Capital does not come to rest.")
end

"""
The path that households expect for p, from the period in which it is `p_now`. The Markov chain
starts in the two states around `p_now`, with the probabilities that make `p_now` the average.
"""
function expected_probability(grid, p_now, periods)
    (; p, Q) = grid
    j = searchsortedlast(p, p_now)
    distribution = zeros(length(p))
    distribution[j+1] = (p_now - p[j]) / (p[j+1] - p[j])
    distribution[j] = 1 - distribution[j+1]
    path = zeros(periods)
    for t in 1:periods
        path[t] = dot(distribution, p)
        distribution = Q' * distribution
    end
    return path
end

# Impulse responses --------------------------------------------------------------------------

"The periods of the impulse responses. The shock is in period 0."
const QUARTERS = -5:24

"""
    responses(m, shock)
    responses(solution, shock) -> (; Y, C, I, N, K, z, p, risk_free, government_bond, equity, levered)

Responses to a shock in period 0, for the periods `QUARTERS`:

- `:tfp`, a normal shock to TFP of one standard deviation;
- `:disaster`;
- `:probability`, a doubling of p, which then follows the path that households expect.

Otherwise there are no normal shocks and no disasters, and p is at its long-run average. The
quantities and p are in percent deviations from the path without the shock, on which they
grow at a constant rate or not at all. The returns are in percent a quarter, in levels.
"""
responses(m::DisasterParameters, shock::Symbol) = responses(solve(m), shock)

function responses(solution, shock::Symbol)
    shock in (:tfp, :disaster, :probability) || error("There is no shock called $shock.")
    m = solution.m
    prices = asset_prices(solution)

    # One more period at the start, because the first period has no returns.
    n_before = 1 - first(QUARTERS)
    periods = n_before + last(QUARTERS) + 1
    ε, disaster, p = zeros(periods), falses(periods), fill(m.p̄, periods)
    without = path(solution, prices; ε, disaster, p)
    shock == :tfp && (ε[n_before+1] = 1)
    shock == :disaster && (disaster[n_before+1] = true)
    if shock == :probability
        p[n_before+1:end] = expected_probability(solution.grid, 2m.p̄, periods - n_before)
    end
    with = path(solution, prices; ε, disaster, p)

    deviations = NamedTuple(name => 100 * (with[name] ./ without[name] .- 1)[2:end]
                            for name in (:Y, :C, :I, :N, :K, :z))
    returns = NamedTuple(name => with[name][2:end] for name in keys(prices))
    return (; deviations..., p = 100 * (p ./ m.p̄ .- 1)[2:end], returns...)
end
