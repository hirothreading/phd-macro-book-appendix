# The real business cycle model with log utility in consumption and leisure, ln C + θ ln(1 - N),
# solved with gensys: the model behind the table of RBC model moments in the chapter on the real
# business cycle model. Every variable is a log deviation from the steady state, and K is
# capital at the end of the period. The calibration is that of Sims (2017).

include(joinpath(@__DIR__, "..", "gensys_model.jl"))
include("hp_moments.jl")

const VARIABLES = [:Y, :C, :I, :N, :PROD, :W, :RF, :A]

function log_leisure_model(; β = 0.99, α = 0.33, δ = 0.02, ρ = 0.974, sd = 0.009, N_ss = 0.33)
    s = α * δ / (1 / β + δ - 1)                              # investment share of output
    r = 1 - β * (1 - δ)                                      # weight of the marginal product of capital
    model = GensysModel([VARIABLES; :K; :EC; :EY]; shocks = [:EPS_A])
    (; Y, C, I, N, PROD, W, RF, A, K, EC, EY) = variables(model)

    equation!(model, C - EC + r * (EY - K))                          # Euler equation for capital
    equation!(model, C - EC + RF)                                    # Euler equation for a riskless bond
    equation!(model, N_ss / (1 - N_ss) * N - W + C)                  # labour supply
    equation!(model, W - Y + N)                                      # labour demand
    equation!(model, PROD - Y + N)                                   # labour productivity
    equation!(model, Y - A - (1 - α) * N; lagged = α * K)            # production
    equation!(model, Y - (1 - s) * C - s * I)                        # resource constraint
    equation!(model, K - δ * I; lagged = (1 - δ) * K)                # capital
    equation!(model, A; lagged = ρ * A, shock = :EPS_A => sd)        # technology
    expectation!(model, EC, C)                                       # EC is EₜCₜ₊₁
    expectation!(model, EY, Y)                                       # EY is EₜYₜ₊₁
    return model
end

"The business cycle moments of the HP-filtered variables, one row per variable."
function moments(solution; points = 512)
    Γ0, Γ1, Γ4 = hp_autocovariances(solution, (0, 1, 4); points)
    sd = sqrt.(diag(Γ0))
    rows = [place(solution.names, name) for name in VARIABLES]
    output = place(solution.names, :Y)
    correlation(Γ, a, b) = Γ[a, b] / (sd[a] * sd[b])
    return DataFrame(
        variable = String.(VARIABLES),
        sd = sd[rows],
        relative_sd = sd[rows] / sd[output],
        corr_output = [correlation(Γ0, row, output) for row in rows],
        autocorrelation = [correlation(Γ1, row, row) for row in rows],
        corr_output_lag4 = [correlation(Γ4, row, output) for row in rows],     # with output at t-4
        corr_output_lead4 = [correlation(Γ4, output, row) for row in rows])    # with output at t+4
end

"The file of `results/`: the moments."
results() = ["moments.csv" => moments(solve(log_leisure_model()))]
