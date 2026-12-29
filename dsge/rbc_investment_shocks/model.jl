# The real business cycle model with neutral and investment-specific technology shocks, solved
# with gensys: the model of the chapter on real dynamics in the RBC model, with logarithmic
# utility of consumption. Every variable is a percentage deviation from the steady state. k is
# capital at the start of the period and k_next the capital chosen in the period, kₜ₊₁ in the book.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

const VARIABLES = [:c, :l, :y, :i, :k, :A, :zeta]

function investment_shocks_model(; β = 0.99, α = 0.36, δ = 0.025, φ = 1, ρ = 0.95, τ = 0.71)
    s = α * δ / (1 / β + δ - 1)                              # investment share of output
    r = 1 - β * (1 - δ)                                      # weight of the marginal product of capital
    model = GensysModel([VARIABLES; :k_next; :Ec; :Ey; :Ezeta]; shocks = [:EPS_A, :EPS_ZETA])
    (; c, l, y, i, k, A, zeta, k_next, Ec, Ey, Ezeta) = variables(model)

    equation!(model, (1 + φ) * l + c - y)                            # labour market
    # Euler equation: a unit of capital costs 1/ζ units of output, today and tomorrow
    equation!(model, c + zeta - Ec + r * (Ey - k_next) - β * (1 - δ) * Ezeta)
    equation!(model, y - A - α * k - (1 - α) * l)                    # production
    equation!(model, y - (1 - s) * c - s * i)                        # resource constraint
    equation!(model, k_next - (1 - δ) * k - δ * (zeta + i))          # capital
    equation!(model, k; lagged = k_next)                             # capital at the start of the period
    equation!(model, A; lagged = ρ * A, shock = :EPS_A => 1)         # neutral technology
    equation!(model, zeta; lagged = τ * zeta, shock = :EPS_ZETA => 1)    # investment-specific technology
    expectation!(model, Ec, c)                                       # Ec is Eₜcₜ₊₁
    expectation!(model, Ey, y)                                       # Ey is Eₜyₜ₊₁
    expectation!(model, Ezeta, zeta)                                 # Ezeta is Eₜζₜ₊₁
    return model
end

"The files of `results/`: the responses to a one percent shock to each technology."
function results()
    solution = solve(investment_shocks_model())
    irfs(shock) = impulse_responses(solution, shock)[:, [:period; VARIABLES]]
    return ["irfs_neutral.csv" => irfs(:EPS_A),
            "irfs_investment_specific.csv" => irfs(:EPS_ZETA)]
end
