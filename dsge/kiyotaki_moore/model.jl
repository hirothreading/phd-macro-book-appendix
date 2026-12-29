# The simple model of Kiyotaki and Moore (1997), solved with gensys. The equations are the
# equilibrium conditions of the chapter "Financial Frictions", with both constraints binding, and
# the definition of output, log-linearised about the steady state. A 1 in a name stands for the
# prime of the chapter's symbol: k is the land of farmers, k1 (k') that of gatherers. Land and debt
# are chosen in the period, and the land produces in the next one.
#
# Farmers owe almost the whole value of their land, so with land and debt of the period before as
# two separate states, rounding leaves only about 8 digits. The budget constraint is therefore
# written with one state, the net worth n carried into the next period, (a + q̄)k - b/β′ in levels
# about its steady state.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:x, :x1, :k, :k1, :b, :q, :mu, :varphi, :Y]

"The productivity shock: 0.0001 percent, for one period."
const SHOCK = 1e-6

"The steady state in which the borrowing and the consumption constraint bind."
function steady_state(; β, β1, m, K̄, a, c, z, α)
    q = a / (1 - β1)
    k1 = (β1 * α / a)^(1 / (1 - α)) - z
    k = K̄ - m * k1
    b = β1 * q * k
    x = c * k
    x1 = a * k / m + (z + k1)^α
    varphi = (a * (β - 1) + β * c) / (a * (1 - β))
    mu = (β1 - β) * (1 + varphi)
    return (; x, x1, k, k1, b, q, mu, varphi, Y = x + m * x1)
end

function kiyotaki_moore_model(; β = 0.98, β1 = 0.99, m = 0.5, K̄ = 1.0, a = 0.7, c = 0.3,
                              z = 0.01, α = 1 / 3)
    s = steady_state(; β, β1, m, K̄, a, c, z, α)
    G1 = α * (z + s.k1)^(α - 1)                  # marginal product of gatherers
    G2 = α * (α - 1) * (z + s.k1)^(α - 2)        # and its slope
    model = GensysModel([VARIABLES; :n; :Eq; :Evarphi]; shocks = [:EPS])
    (; x, x1, k, k1, b, q, mu, varphi, Y, n, Eq, Evarphi) = variables(model)
    ε = :EPS

    # Farmers' choice of debt: 1 + φₜ = (β(1 + φₜ₊₁) + μₜ)/β′
    equation!(model, β1 * s.varphi * varphi - β * s.varphi * Evarphi - s.mu * mu)
    # Farmers' choice of land: qₜ(1 + φₜ) + βcφₜ₊₁ = β(1 + φₜ₊₁)(a + c + qₜ₊₁) + μₜqₜ₊₁
    equation!(model, s.q * (1 + s.varphi) * q + s.q * s.varphi * varphi +
                     β * c * s.varphi * Evarphi - β * (1 + s.varphi) * s.q * Eq -
                     β * s.varphi * (a + c + s.q) * Evarphi - s.mu * s.q * (mu + Eq))
    # Farmers' budget constraint, with xₜ = (1 + ϵₜ)ckₜ₋₁: qₜkₜ - bₜ = (qₜ + a(1 + ϵₜ))kₜ₋₁ - bₜ₋₁/β′
    equation!(model, s.q * s.k * k - s.b * b; lagged = n, shock = ε => a * s.k)
    equation!(model, n - (s.q + a) * s.k * k + s.b / β1 * b)          # net worth
    equation!(model, b - Eq - k)                                     # borrowing constraint
    # Gatherers' choice of land: qₜ = β′(G′(k′ₜ) + qₜ₊₁)
    equation!(model, s.q * q - β1 * G2 * s.k1 * k1 - β1 * s.q * Eq)
    equation!(model, s.Y * Y - s.x * x - m * s.x1 * x1)              # resource constraint
    equation!(model, s.k * k + m * s.k1 * k1)                        # land market
    equation!(model, x; lagged = k, shock = ε => 1)                  # consumption constraint
    equation!(model, s.Y * Y; lagged = (a + c) * s.k * k + m * G1 * s.k1 * k1,
              shock = ε => s.Y)                                      # output
    expectation!(model, Eq, q)                                       # Eq is Eₜqₜ₊₁
    expectation!(model, Evarphi, varphi)                             # Evarphi is Eₜφₜ₊₁
    return model
end

"""
The files of `results/`: the responses to a productivity shock of 0.0001 percent in period 0, over
periods 0 to 12, in percent deviations from the steady state.
"""
function results()
    solution = solve(kiyotaki_moore_model())
    irfs = impulse_responses(solution, :EPS; periods = 13, size = SHOCK)
    irfs[!, VARIABLES] .*= 100
    return ["irfs.csv" => irfs[:, [:period; VARIABLES]]]
end
