# The basic model of Iacoviello (2005), solved with gensys. The equations are the full set of
# log-linear conditions of the chapter "Financial Frictions", in the same order, followed by the
# three price-setting conditions that the Phillips curve stands for. Every variable is a log
# deviation from the steady state. A 1 in a name stands for the prime of the chapter's symbol: c
# is the consumption of entrepreneurs, c1 (c') that of patient households.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:c1, :h1, :L, :c, :h, :b, :Y, :X, :q, :w, :R, :pi, :pi_star, :z_1, :z_2, :lambda]

"The monetary policy shock in percent: 0.29 percentage points at a quarterly rate."
const POLICY_SHOCK = 0.29

function iacoviello_model(; β = 0.99, γ = 0.98, υ = 0.03, j = 0.1, m = 0.89, η = 1.01,
                          θ = 0.75, X̄ = 1.05, r_R = 0.73, r_π = 0.27, r_Y = 0.0)
    # The steady state, with output equal to 1 and a stock of housing of 1
    γₑ = m * β + (1 - m) * γ
    qh = γ * υ / (1 - γₑ) / X̄                   # value of the entrepreneurs' housing
    b̄ = β * m * qh                              # debt
    c̄ = υ / X̄ * (1 - m * β) * (1 - γ) / (1 - γₑ)
    c̄1 = 1 - c̄
    h̄ = 1 / (1 + j / (1 - β) * c̄1 / qh)
    h̄1 = 1 - h̄
    wL = (1 - υ) / X̄                            # wage bill
    λc = β - γ                                  # multiplier times consumption
    κ = (1 - θ) * (1 - θ * β) / θ
    ε = X̄ / (X̄ - 1)                             # elasticity of substitution between goods
    mpk = υ / X̄ / qh                            # marginal product of housing over its price

    expected = [:c1, :c, :q, :pi, :Y, :X, :z_2]
    model = GensysModel([VARIABLES; :rr; Symbol.(:E_, expected)]; shocks = [:EPS_R])
    (; c1, h1, L, c, h, b, Y, X, q, w, R, pi, pi_star, z_1, z_2, lambda, rr,
       E_c1, E_c, E_q, E_pi, E_Y, E_X, E_z_2) = variables(model)

    # Patient households' demand for housing
    equation!(model, q - (1 - β) * (c1 - h1) - β * c1 + β * E_c1 - β * E_q)
    equation!(model, (η - 1) * L - w + c1)                           # labour supply
    equation!(model, c1 - E_c1 + rr)                                 # Euler equation, patient
    equation!(model, υ * L + w + X; lagged = υ * h)                  # labour demand
    # Entrepreneurs' demand for housing
    equation!(model, q - γ * (mpk + 1) * (c - E_c) - γ * mpk * (E_Y - E_X - h) -
                     γ * E_q - m * λc * (lambda + c + E_q + E_pi))
    # Entrepreneurs' Euler equation
    equation!(model, -c + γ / β * E_c - γ / β * rr - λc / β * (lambda + R))
    equation!(model, b - E_q - h + rr)                               # borrowing constraint
    equation!(model, pi + κ * X - β * E_pi)                          # Phillips curve
    equation!(model, R; lagged = r_R * R + (1 - r_R) * ((1 + r_π) * pi + r_Y * Y),
              shock = :EPS_R => 1)                                   # interest rate rule
    equation!(model, Y - (1 - υ) * L; lagged = υ * h)                # production
    equation!(model, Y - c̄ * c - c̄1 * c1)                            # resource constraint
    equation!(model, h1 + h̄ / h̄1 * h)                                # housing market
    # Entrepreneurs' budget constraint
    equation!(model, c̄ * c - b̄ * b + qh * h - b̄ / β * pi + wL * (w + L) - (Y - X) / X̄;
              lagged = qh * h - b̄ / β * (R + b))
    equation!(model, rr - R + E_pi)                                  # real interest rate

    # Price setting: the price level, and the second auxiliary variable of the reset price
    equation!(model, pi_star - θ / (1 - θ) * pi)
    equation!(model, z_2 - (1 - θ * β) * Y - θ * β * (c1 - E_c1 + (ε - 1) * E_pi + E_z_2))
    equation!(model, pi_star - z_1 + z_2)                            # reset price

    for (expectation, name) in zip((E_c1, E_c, E_q, E_pi, E_Y, E_X, E_z_2),
                                   (c1, c, q, pi, Y, X, z_2))
        expectation!(model, expectation, name)
    end
    return model
end

"""
The files of `results/`: the responses to a monetary policy shock of 0.29 percentage points in
quarter 0, over quarters 0 to 40, in percent deviations from the steady state, with the sum of
the responses of output up to the quarter.
"""
function results()
    solution = solve(iacoviello_model())
    irfs = impulse_responses(solution, :EPS_R; periods = 41, size = POLICY_SHOCK)
    irfs = irfs[:, [:period; VARIABLES]]
    irfs.Y_cumulative = cumsum(irfs.Y)
    return ["monetary_irfs.csv" => irfs]
end
