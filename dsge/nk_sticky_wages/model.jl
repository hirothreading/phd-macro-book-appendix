# The New Keynesian model with sticky prices and sticky wages, solved with gensys. The equations
# are the log-linear system of the chapter on labour market rigidities in the New Keynesian
# model, with its calibration. Every variable is a percentage deviation from the steady state,
# and rates are quarterly, in percentage points.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:y, :n, :mc, :i, :mrs, :mu_w, :w, :a, :pi, :pi_w, :mu_p, :y_gap, :r]

const CALIBRATION = (
    ϵ_p = 10, ϵ_w = 10,         # elasticities of substitution between goods and types of labour
    ϕ_p = 0.75, ϕ_w = 0.75,     # Calvo parameters for prices and wages
    β = 0.99,                   # discount factor
    σ = 1,                      # relative risk aversion
    φ = 1,                      # inverse Frisch elasticity
    ρ_a = 0.95,                 # persistence of technology
    ρ_i = 0.8, ϕ_π = 1.5,       # interest rate rule
    sd_a = 1, sd_i = 0.25,      # standard deviations of the shocks
)

"The slopes of the Phillips curves for prices and wages."
function slopes((; ϵ_w, ϕ_p, ϕ_w, β, φ))
    λ_p = (1 - ϕ_p) * (1 - ϕ_p * β) / ϕ_p
    λ_w = (1 - ϕ_w) * (1 - ϕ_w * β) / (ϕ_w * (1 + ϵ_w * φ))
    return (; λ_p, λ_w)
end

"""
The model with or without each rigidity. `policy` is `:taylor_rule` or one of three targeting
rules: `:price_inflation_targeting`, `:wage_inflation_targeting` or `:gap_targeting`. A targeting
rule takes the place of the interest rate rule, so eps_i then has no effect.
"""
function sticky_wage_model(; sticky_prices = true, sticky_wages = true, policy = :taylor_rule)
    (; β, σ, φ, ρ_a, ρ_i, ϕ_π, sd_a, sd_i) = CALIBRATION
    (; λ_p, λ_w) = slopes(CALIBRATION)
    expectations = sticky_wages ? [:Ey, :Epi, :Epi_w] : [:Ey, :Epi]
    model = GensysModel([VARIABLES; expectations]; shocks = [:eps_a, :eps_i])
    x = variables(model)
    (; y, n, mc, i, mrs, mu_w, w, a, pi, pi_w, mu_p, y_gap, r, Ey, Epi) = x

    equation!(model, y - Ey + (i - Epi) / σ)                         # dynamic IS equation
    equation!(model, mc - w + a)                                     # real marginal cost
    equation!(model, y - a - n)                                      # production
    if sticky_prices
        equation!(model, pi - λ_p * mc - β * Epi)                    # Phillips curve for prices
    else
        equation!(model, mc)                                         # constant real marginal cost
    end
    if sticky_wages
        equation!(model, pi_w + λ_w * mu_w - β * x.Epi_w)            # Phillips curve for wages
        expectation!(model, x.Epi_w, pi_w)                           # Epi_w is Eₜpi_wₜ₊₁
    else
        equation!(model, mu_w)                                       # constant wage markup
    end
    equation!(model, mu_w - w + mrs)                                 # wage markup
    equation!(model, mrs - φ * n - σ * y)                            # marginal rate of substitution
    equation!(model, pi_w - w - pi; lagged = -w)                     # wage inflation
    if policy == :taylor_rule
        # interest rate rule
        equation!(model, i - (1 - ρ_i) * ϕ_π * pi; lagged = ρ_i * i, shock = :eps_i => sd_i)
    elseif policy == :price_inflation_targeting
        equation!(model, pi)                                         # price inflation is zero
    elseif policy == :wage_inflation_targeting
        equation!(model, pi_w)                                       # wage inflation is zero
    elseif policy == :gap_targeting
        equation!(model, y_gap)                                      # the output gap is zero
    else
        error("There is no policy $policy.")
    end
    equation!(model, a; lagged = ρ_a * a, shock = :eps_a => sd_a)    # technology

    equation!(model, mu_p + mc)                                      # price markup
    equation!(model, y_gap - y + (1 + φ) / (σ + φ) * a)              # gap from natural output
    equation!(model, r - i + Epi)                                    # real interest rate
    expectation!(model, Ey, y)                                       # Ey is Eₜyₜ₊₁
    expectation!(model, Epi, pi)                                     # Epi is Eₜpiₜ₊₁
    return model
end

"""
The variances of the output gap and of price and wage inflation, in percent squared, when only
technology shocks hit the economy, and the expected loss in a single period. The loss is in
squared log points, hence the division by 100².
"""
function welfare_loss(policy)
    (; ϵ_p, ϵ_w, σ, φ) = CALIBRATION
    (; λ_p, λ_w) = slopes(CALIBRATION)
    solution = solve(sticky_wage_model(; policy))
    Σ = covariance(solution; variances = [1, 0])                     # eps_a, eps_i
    variance(name) = Σ[place(solution.names, name), place(solution.names, name)]
    var_y_gap, var_pi, var_pi_w = variance(:y_gap), variance(:pi), variance(:pi_w)
    κ = (σ + φ) * λ_p
    loss = (κ / ϵ_p * var_y_gap + var_pi + λ_p / λ_w * ϵ_w / ϵ_p * var_pi_w) / 2 / 100^2
    return (; policy = String(policy), var_y_gap, var_pi, var_pi_w, loss)
end

"""
The files of `results/`: the responses to a technology shock and an interest rate shock of one
standard deviation, for three combinations of the rigidities, and the welfare losses under four
policies.
"""
function results()
    files = Pair{String,DataFrame}[]
    for (name, rigidities) in ["both_sticky" => (;),
                               "only_prices_sticky" => (; sticky_wages = false),
                               "only_wages_sticky" => (; sticky_prices = false)]
        solution = solve(sticky_wage_model(; rigidities...))
        responses(shock) = impulse_responses(solution, shock; periods = 21)[:, [:period; VARIABLES]]
        push!(files, "technology_$(name)_irfs.csv" => responses(:eps_a),
                     "interest_rate_$(name)_irfs.csv" => responses(:eps_i))
    end
    policies = [:taylor_rule, :price_inflation_targeting, :wage_inflation_targeting, :gap_targeting]
    push!(files, "welfare_losses.csv" => DataFrame(welfare_loss.(policies)))
    return files
end
