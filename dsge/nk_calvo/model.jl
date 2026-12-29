# The New Keynesian model with Calvo pricing of the chapter "The New Keynesian DSGE Model",
# under a money growth rule and under a Taylor rule, solved with gensys. The equations are
# log-linear about the steady state with zero inflation, where price dispersion does not move.
#
# Quantities are log deviations from steady state, in percent. PI, I and R are deviations of the
# net inflation, nominal interest and real interest rates, in percentage points per quarter.
# The log deviation of the gross nominal rate, the chapter's î, is then βI.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

# The variables of the files in results/, without the price level P and nominal money M
const VARIABLES = [:A, :Y, :Y_f, :N, :mc, :m, :y_gap, :pi, :i, :r]

function nk_calvo_model(rule; β = 0.99, σ = 1, φ = 1, ϕ = 0.75, ρ_a = 0.95,
                        ρ_m = 0.0, ρ_i = 0.8, ϕ_π = 1.5, ϕ_y = 0.0)
    κ = (1 - ϕ) * (1 - ϕ * β) / ϕ * (σ + φ)         # slope of the Phillips curve
    money_rule = rule == :money
    names = [VARIABLES; (money_rule ? [:Δm] : Symbol[]); :Ey; :Eπ]
    model = GensysModel(names; shocks = [:EPS_A, money_rule ? :EPS_M : :EPS_I])
    v = variables(model)
    A, Y, Yf, N, MC, M, gap, π, I, R = (v[name] for name in VARIABLES)
    (; Ey, Eπ) = v

    equation!(model, Y - Ey + (β * I - Eπ) / σ)                       # dynamic IS equation
    equation!(model, π - β * Eπ - κ * gap)                            # Phillips curve
    equation!(model, Yf - (1 + φ) / (σ + φ) * A)                      # flexible-price output
    equation!(model, gap - Y + Yf)                                    # output gap
    equation!(model, Y - A - N)                                       # production
    equation!(model, φ * N - MC - A + σ * Y)                          # labour supply
    equation!(model, M - (β - β / (1 - β)) * I - σ * Y)               # money demand
    equation!(model, R - I + Eπ / β)                                  # real interest rate
    equation!(model, A; lagged = ρ_a * A, shock = :EPS_A => 1)        # productivity
    if money_rule
        Δm = v.Δm
        equation!(model, Δm + π; lagged = ρ_m * (Δm + π), shock = :EPS_M => 1)    # money growth
        equation!(model, Δm - M; lagged = -M)                         # growth of real balances
    else
        equation!(model, I - (1 - ρ_i) * (ϕ_π * π + ϕ_y * gap);       # Taylor rule
                  lagged = ρ_i * I, shock = :EPS_I => 1)
    end
    expectation!(model, Ey, Y)                                        # Ey is Eₜŷₜ₊₁
    expectation!(model, Eπ, π)                                        # Eπ is Eₜπₜ₊₁
    return model
end

"""
The responses to one shock over 20 quarters, with the price level, which is the sum of past
inflation, and nominal money M = mP. Neither is stationary, so the model does not contain them.
"""
function responses(solution, shock, size)
    irfs = impulse_responses(solution, shock; periods = 20, size)[:, [:period; VARIABLES]]
    irfs.P = cumsum(irfs.pi)
    irfs.M = irfs.m + irfs.P
    return irfs
end

"""
The files of `results/`: each rule with a productivity and a monetary shock of one standard
deviation, which is 1 percent for productivity and money and 0.25 points for the Taylor rule.
"""
function results()
    money, taylor = solve(nk_calvo_model(:money)), solve(nk_calvo_model(:taylor))
    return ["money_rule_productivity_irfs.csv" => responses(money, :EPS_A, 1),
            "money_rule_monetary_irfs.csv" => responses(money, :EPS_M, 1),
            "taylor_rule_productivity_irfs.csv" => responses(taylor, :EPS_A, 1),
            "taylor_rule_monetary_irfs.csv" => responses(taylor, :EPS_I, 0.25)]
end
