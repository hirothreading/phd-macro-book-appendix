# The extended model of Iacoviello (2005), solved with gensys. The equations are the equilibrium
# conditions of the chapter "Financial Frictions", log-linearised around the steady state. Every
# variable is a percentage deviation from steady state; for the gross rates R and pi these are
# percentage points per quarter. K is capital at the end of the period.
#
# The digit in a name counts the primes of the chapter's symbol: c is the consumption of
# entrepreneurs, c1 (c′) that of patient and c2 (c″) that of impatient households. The housing
# adjustment costs are zero, as in the calibration, and the capital adjustment cost is zero to
# first order, so that it appears only in the two equations for investment.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:c, :c1, :c2, :h, :h1, :h2, :L1, :L2, :I, :K, :Y, :X, :b, :b2, :q, :R, :w1, :w2,
                   :pi, :pi_star, :z_1, :z_2, :v_p, :v, :lambda, :lambda2, :j, :A, :C]
const EXPECTATIONS = [:Ec, :Ec1, :Ec2, :Eq, :Epi, :EY, :EX, :EI, :Ev, :Ez_1, :Ez_2]

"The parameters of the chapter. A period is a quarter."
const PARAMETERS = (
    β = 0.99, γ = 0.98, β2 = 0.95,          # discount factors: patient, entrepreneurs, impatient
    η = 1.01,                               # exponent on labour in utility
    j̄ = 0.1,                                # weight on housing in utility
    μ = 0.3, υ = 0.03,                      # capital share and housing share
    α = 0.64,                               # share of patient households in labour income
    δ = 0.03, ψ = 2,                        # depreciation and capital adjustment cost
    m = 0.89, m2 = 0.55,                    # loan-to-value ratios: entrepreneurs, impatient
    X̄ = 1.05, θ = 0.75,                     # markup, and probability that a price cannot change
    r_R = 0.73, r_π = 0.27, r_Y = 0.13,     # policy rule
    ρ_j = 0.85, ρ_A = 0.803,                # persistence of housing preference and productivity
    s_R = 0.29, s_j = 24.89, s_A = 2.24)    # standard deviations of the shocks, in percent

"The steady state with output and the stock of housing equal to 1, as the chapter derives it."
function steady_state(p)
    (; β, γ, β2, j̄, μ, υ, α, δ, m, m2, X̄) = p
    W1 = α * (1 - μ - υ) / X̄                                # wage bill w̄′L̄′
    W2 = (1 - α) * (1 - μ - υ) / X̄                          # wage bill w̄″L̄″
    I = δ * μ / (X̄ * (1 / γ - (1 - δ)))                     # investment δK̄
    QH = γ * υ / (1 - γ - m * (β - γ)) / X̄                  # housing of entrepreneurs, q̄h̄
    C = (μ + υ) / X̄ - I - (1 - β) * m * QH                  # their consumption c̄
    JC_QH2 = 1 - β2 - m2 * (β - β2)                         # the ratio jc̄″/(q̄h̄″)
    C2 = W2 / (1 + (1 - β) * m2 * j̄ / JC_QH2)               # consumption c̄″
    C1 = 1 - C - C2 - I                                     # consumption c̄′
    QH1, QH2 = j̄ * C1 / (1 - β), j̄ * C2 / JC_QH2            # housing q̄h̄′ and q̄h̄″
    B, B2 = β * m * QH, β * m2 * QH2                        # debt b̄ and b̄″
    return (; W1, W2, I, QH, QH1, QH2, C, C1, C2, B, B2)
end

function iacoviello_model(p = PARAMETERS)
    (; β, γ, β2, η, j̄, μ, υ, α, δ, ψ, m, m2, X̄, θ, r_R, r_π, r_Y, ρ_j, ρ_A) = p
    S = steady_state(p)
    ϵ = X̄ / (X̄ - 1)                         # elasticity of substitution between goods
    mpk = 1 - γ * (1 - δ)                   # γμȲ/(X̄K̄), the discounted marginal product of capital
    mph = γ * υ / (X̄ * S.QH)                # γυȲ/(X̄q̄h̄), that of housing relative to its price
    model = GensysModel([VARIABLES; EXPECTATIONS]; shocks = [:eps_R, :eps_j, :eps_A])
    (; c, c1, c2, h, h1, h2, L1, L2, I, K, Y, X, b, b2, q, R, w1, w2, pi, pi_star, z_1, z_2, v_p,
       v, lambda, lambda2, j, A, C) = variables(model)
    (; Ec, Ec1, Ec2, Eq, Epi, EY, EX, EI, Ev, Ez_1, Ez_2) = variables(model)

    # Patient households
    equation!(model, w1 - c1 - (η - 1) * L1)                         # labour supply
    equation!(model, c1 - Ec1 + R - Epi)                             # Euler equation
    equation!(model, q - c1 - (1 - β) * (j - h1) - β * (Eq - Ec1))   # housing

    # Impatient households; λ̄″c̄″ = β - β″
    equation!(model, w2 - c2 - (η - 1) * L2)                         # labour supply
    equation!(model, c2 + β2 / β * (R - Epi - Ec2) + (β - β2) / β * (lambda2 + R))   # Euler equation
    equation!(model, q - c2 - j̄ * S.C2 / S.QH2 * (j - h2) - β2 * (Eq - Ec2) -
                     m2 * (β - β2) * (lambda2 + Eq + Epi))           # housing
    equation!(model, b2 - Eq - h2 - Epi + R)                         # borrowing constraint
    equation!(model, S.B2 * b2 - S.C2 * c2 - S.QH2 * h2 + S.B2 / β * pi + S.W2 * (w2 + L2);
              lagged = -S.QH2 * h2 + S.B2 / β * (R + b2))            # budget constraint

    # Entrepreneurs; λ̄c̄ = β - γ. Price dispersion v_p multiplies Y in the level of production,
    # and in the marginal products, but it does not move to first order: those of the next
    # period leave it out.
    equation!(model, Y + v_p - A - (1 - μ - υ) * (α * L1 + (1 - α) * L2);
              lagged = μ * K + υ * h)                                # production
    equation!(model, w1 - Y - v_p + L1 + X)                          # demand for labour of patient
    equation!(model, w2 - Y - v_p + L2 + X)                          # and of impatient households
    equation!(model, c + γ / β * (R - Epi - Ec) + (β - γ) / β * (lambda + R))   # Euler equation
    equation!(model, q - c - mph * (EY - EX - h - Ec) - γ * (Eq - Ec) -
                     m * (β - γ) * (lambda + Eq + Epi))              # housing
    equation!(model, v + c - ψ * I; lagged = -ψ * K)                 # investment
    equation!(model, v - γ * δ * ψ * (EI - K) - mpk * (EY - EX - K - Ec) - γ * (1 - δ) * Ev)   # capital
    equation!(model, K - δ * I; lagged = (1 - δ) * K)                # law of motion of capital
    equation!(model, b - Eq - h - Epi + R)                           # borrowing constraint
    equation!(model, S.B * b - S.C * c - S.QH * h + S.B / β * pi - S.W1 * (w1 + L1) -
                     S.W2 * (w2 + L2) - S.I * I + (Y + v_p - X) / X̄;
              lagged = -S.QH * h + S.B / β * (R + b))                # budget constraint

    # Retailers. The reset price is the ratio of two sums, discounted real marginal costs (z_1)
    # and discounted sales (z_2).
    equation!(model, z_1 - (1 - θ * β) * (Y - X) - θ * β * (c1 - Ec1 + ϵ * Epi + Ez_1))         # costs
    equation!(model, z_2 - (1 - θ * β) * Y - θ * β * (c1 - Ec1 + (ϵ - 1) * Epi + Ez_2))         # sales
    equation!(model, pi_star - z_1 + z_2)                            # reset price
    equation!(model, θ * pi - (1 - θ) * pi_star)                     # evolution of the price level
    equation!(model, v_p + ϵ * (1 - θ) * pi_star - ϵ * θ * pi; lagged = θ * v_p)   # price dispersion

    # Monetary policy
    equation!(model, R; lagged = r_R * R + (1 - r_R) * ((1 + r_π) * pi + r_Y * Y),
              shock = :eps_R => p.s_R)                               # policy rule

    # Market clearing and aggregate consumption
    equation!(model, Y - S.C * c - S.C1 * c1 - S.C2 * c2 - S.I * I)  # goods
    equation!(model, S.QH * h + S.QH1 * h1 + S.QH2 * h2)             # housing
    equation!(model, (S.C + S.C1 + S.C2) * C - S.C * c - S.C1 * c1 - S.C2 * c2)   # consumption

    # Shock processes
    equation!(model, j; lagged = ρ_j * j, shock = :eps_j => p.s_j)   # housing preference
    equation!(model, A; lagged = ρ_A * A, shock = :eps_A => p.s_A)   # productivity

    # Ec is Eₜcₜ₊₁, and so on
    for (expectation, variable) in [Ec => c, Ec1 => c1, Ec2 => c2, Eq => q, Epi => pi, EY => Y,
                                    EX => X, EI => I, Ev => v, Ez_1 => z_1, Ez_2 => z_2]
        expectation!(model, expectation, variable)
    end
    return model
end

"The files of `results/`: the responses to the three shocks, each of one standard deviation."
function results()
    solution = solve(iacoviello_model())
    responses(shock) = impulse_responses(solution, shock)[:, [:period; VARIABLES]]
    return ["monetary_irfs.csv" => responses(:eps_R),
            "productivity_irfs.csv" => responses(:eps_A),
            "housing_irfs.csv" => responses(:eps_j)]
end
