# The model of Smets and Wouters (2007): the impulse responses and the variance decomposition that
# Dynare computes at the posterior mode against a second solution of the model's equations with
# solve_linear_re, the decomposition of output at the parameters of the paper, the estimates against
# those of the paper, and the convergence of the Metropolis-Hastings chains.

module TestSmetsWouters

using Test, BookCode, CSV, DataFrames

const FOLDER = joinpath(@__DIR__, "..", "dynare", "smets_wouters_2007")
read_results(file) = CSV.read(joinpath(FOLDER, "results", file), DataFrame)

const POSTERIOR = read_results("posterior.csv")
const MODE = NamedTuple(Symbol.(POSTERIOR.parameter) .=> POSTERIOR.mode)

# The estimates in Tables 1A and 1B of the paper.
const PUBLISHED = CSV.read(joinpath(FOLDER, "published_estimates.csv"), DataFrame)
const PUBLISHED_MODE = NamedTuple(Symbol.(PUBLISHED.parameter) .=> PUBLISHED.mode)

# The ending _lag means dated t - 1, and _f the economy with flexible prices and wages. There, r_f
# is substituted out: r_f + eps_b = Q_1 Q_f₊₁ + (1 - Q_1) R_k_f₊₁ - Q_f.
const JUMPS = [:C, :I, :Q, :π, :w, :C_f, :Q_f]
const DISTURBANCES = [:eps_a, :eps_b, :eps_g, :eps_i, :eps_r, :eps_p, :eps_w]
const STATES = [:C_lag, :I_lag, :w_lag, :π_lag, :K_lag, :R_lag, :gap_lag, :C_f_lag, :I_f_lag,
                :K_f_lag, DISTURBANCES..., :eta_p, :eta_w]
const STATIC = [:Y, :K_s, :z, :R_k, :L, :mu_p, :mu_w, :R, :gap,
                :Y_f, :K_s_f, :z_f, :R_k_f, :L_f, :w_f, :I_f]
const NAMES = [JUMPS; STATES; STATIC]
const SHOCKS = [:eta_a, :eta_b, :eta_g, :eta_i, :eta_r, :eta_p, :eta_w]

"The steady state and the coefficients of the equations, from the formulas of the paper."
function coefficients(p)
    δ, G_y, Φ_w, curv_p, curv_w = 0.025, 0.18, 1.5, 10, 10      # fixed in the estimation
    γ, β = 1 + p.gamma_bar / 100, 1 / (1 + p.beta_rate / 100)
    βγ, h = β * γ^(1 - p.sigma_c), p.lambda / γ
    R_k = γ^p.sigma_c / β - (1 - δ)
    I_y = (γ - 1 + δ) * p.alpha / R_k
    C_y = 1 - G_y - I_y
    K_1 = (1 - δ) / γ
    return (; h, C_y, I_y, z_y = p.alpha,
            C_1 = h / (1 + h),
            C_2 = (p.sigma_c - 1) * (1 - p.alpha) / (Φ_w * C_y) / (p.sigma_c * (1 + h)),
            C_3 = (1 - h) / ((1 + h) * p.sigma_c),
            I_1 = 1 / (1 + βγ), I_2 = 1 / ((1 + βγ) * γ^2 * p.varphi),
            Q_1 = (1 - δ) / (R_k + 1 - δ),
            K_1, K_2 = (1 - K_1) * (1 + βγ) * γ^2 * p.varphi,
            z_1 = (1 - p.psi) / p.psi,
            π_1 = p.iota_p / (1 + βγ * p.iota_p), π_2 = βγ / (1 + βγ * p.iota_p),
            π_3 = (1 - βγ * p.xi_p) * (1 - p.xi_p) /
                  ((1 + βγ * p.iota_p) * p.xi_p * ((p.Phi_p - 1) * curv_p + 1)),
            W_1 = 1 / (1 + βγ), W_2 = (1 + βγ * p.iota_w) / (1 + βγ), W_3 = p.iota_w / (1 + βγ),
            W_4 = (1 - βγ * p.xi_w) * (1 - p.xi_w) /
                  ((1 + βγ) * p.xi_w * ((Φ_w - 1) * curv_w + 1)))
end

"""
The equations a·EₜWₜ₊₁ = d·Wₜ, each given as `(next, now)` with the coefficients by name. The
equations with a future side come first, and those that hold within the period last.
"""
function equations(p, c)
    α = p.alpha
    dynamic = [
        ((C = 1 - c.C_1, L = -c.C_2, π = c.C_3),                                # consumption
         (C = 1, C_lag = -c.C_1, L = -c.C_2, R = c.C_3, eps_b = c.C_3)),
        ((I = 1 - c.I_1,), (I = 1, I_lag = -c.I_1, Q = -c.I_2, eps_i = -1)),    # investment
        ((Q = c.Q_1, R_k = 1 - c.Q_1, π = 1), (Q = 1, R = 1, eps_b = 1)),       # value of capital
        ((π = c.π_2,), (π = 1, π_lag = -c.π_1, mu_p = c.π_3, eps_p = -1)),      # prices
        ((w = 1 - c.W_1, π = 1 - c.W_1),                                        # wages
         (w = 1, w_lag = -c.W_1, π = c.W_2, π_lag = -c.W_3, mu_w = c.W_4, eps_w = -1)),
        ((C_f = 1 - c.C_1, L_f = -c.C_2, Q_f = -c.C_3 * c.Q_1, R_k_f = -c.C_3 * (1 - c.Q_1)),
         (C_f = 1, C_f_lag = -c.C_1, L_f = -c.C_2, Q_f = -c.C_3)),
        ((I_f = 1 - c.I_1,), (I_f = 1, I_f_lag = -c.I_1, Q_f = -c.I_2, eps_i = -1)),
        ((C_lag = 1,), (C = 1,)),
        ((I_lag = 1,), (I = 1,)),
        ((w_lag = 1,), (w = 1,)),
        ((π_lag = 1,), (π = 1,)),
        ((K_lag = 1,), (K_lag = c.K_1, I = 1 - c.K_1, eps_i = c.K_2)),
        ((R_lag = 1,), (R = 1,)),
        ((gap_lag = 1,), (gap = 1,)),
        ((C_f_lag = 1,), (C_f = 1,)),
        ((I_f_lag = 1,), (I_f = 1,)),
        ((K_f_lag = 1,), (K_f_lag = c.K_1, I_f = 1 - c.K_1, eps_i = c.K_2)),
        ((eps_a = 1,), (eps_a = p.rho_a,)),
        ((eps_b = 1,), (eps_b = p.rho_b,)),
        ((eps_g = 1,), (eps_g = p.rho_g,)),
        ((eps_i = 1,), (eps_i = p.rho_I,)),
        ((eps_r = 1,), (eps_r = p.rho_r,)),
        ((eps_p = 1,), (eps_p = p.rho_p, eta_p = -p.mu_ma_p)),
        ((eps_w = 1,), (eps_w = p.rho_w, eta_w = -p.mu_ma_w)),
        ((eta_p = 1,), (;)),
        ((eta_w = 1,), (;))]
    static = [
        (Y = 1, K_s = -p.Phi_p * α, L = -p.Phi_p * (1 - α), eps_a = -p.Phi_p),
        (K_s = 1, K_lag = -1, z = -1),
        (z = 1, R_k = -c.z_1),
        (R_k = 1, K_s = 1, L = -1, w = -1),
        (Y = 1, C = -c.C_y, I = -c.I_y, z = -c.z_y, eps_g = -1),
        (mu_p = 1, K_s = -α, L = α, eps_a = -1, w = 1),
        (mu_w = 1, w = -1, L = p.sigma_l, C = 1 / (1 - c.h), C_lag = -c.h / (1 - c.h)),
        (R = 1, R_lag = -p.rho, π = -(1 - p.rho) * p.R_pi, gap = -(1 - p.rho) * p.R_y - p.R_dy,
         gap_lag = p.R_dy, eps_r = -1),
        (gap = 1, Y = -1, Y_f = 1),
        (Y_f = 1, K_s_f = -p.Phi_p * α, L_f = -p.Phi_p * (1 - α), eps_a = -p.Phi_p),
        (K_s_f = 1, K_f_lag = -1, z_f = -1),
        (z_f = 1, R_k_f = -c.z_1),
        (R_k_f = 1, K_s_f = 1, L_f = -1, w_f = -1),
        (Y_f = 1, C_f = -c.C_y, I_f = -c.I_y, z_f = -c.z_y, eps_g = -1),
        (K_s_f = α, L_f = -α, eps_a = 1, w_f = -1),
        (w_f = 1, L_f = -p.sigma_l, C_f = -1 / (1 - c.h), C_f_lag = c.h / (1 - c.h))]
    return [dynamic; [((;), equation) for equation in static]]
end

"The states after each shock of one standard deviation, one column per shock."
function impact_matrix(p, c)
    effects = [(eps_a = p.eta_a, eps_g = p.rho_ga * p.eta_a), (eps_b = -p.eta_b / c.C_3,),
               (eps_g = p.eta_g,), (eps_i = p.eta_i,), (eps_r = p.eta_r,),
               (eps_p = p.eta_p, eta_p = p.eta_p), (eps_w = p.eta_w, eta_w = p.eta_w)]
    return [get(effect, state, 0.0) for state in STATES, effect in effects]
end

"Responses at the parameters `p`: a table for each shock, with one row per quarter."
function julia_irfs(p; periods)
    c = coefficients(p)
    system = equations(p, c)
    matrix(side) = [Float64(get(equation[side], name, 0)) for equation in system, name in NAMES]
    solution = solve_linear_re(matrix(1), matrix(2); n_jump = length(JUMPS), n_state = length(STATES))
    H0 = impact_matrix(p, c)
    return Dict(shock => rename!(DataFrame(impulse_responses(solution, H0[:, j]; periods), NAMES),
                                 :π => :pi) for (j, shock) in enumerate(SHOCKS))
end

"The percent of the forecast error variance of a variable that is due to each of the SHOCKS."
function variance_shares(irfs, variable, horizon)
    variance = [sum(abs2, irfs[shock][1:horizon, variable]) for shock in SHOCKS]
    return 100 * variance / sum(variance)
end

const IRFS = julia_irfs(MODE; periods = 99)

@testset "Smets and Wouters: Dynare against solve_linear_re" begin
    dynare = read_results("mode_irfs.csv")
    for group in groupby(dynare, [:shock, :variable])
        shock, variable = Symbol(first(group.shock)), Symbol(first(group.variable))
        @test group.response ≈ IRFS[shock][1:nrow(group), variable] atol = 1e-8
    end

    for row in eachrow(read_results("variance_decomposition.csv"))
        @test collect(row[SHOCKS]) ≈ variance_shares(IRFS, row.variable, row.horizon) atol = 1e-6
    end
end

@testset "Smets and Wouters: output at two years, our mode and the mode of the paper" begin
    # The mode of the paper has two decimals. As in the .mod file, the standard deviation of the
    # risk premium shock is measured by its direct effect on consumption.
    paper_irfs = julia_irfs(PUBLISHED_MODE; periods = 99)
    share(irfs, horizon, shocks...) =
        sum(variance_shares(irfs, :Y, horizon)[findfirst(==(shock), SHOCKS)] for shock in shocks)
    for (irfs, two_shocks, three_shocks, first_above_half) in
        ((IRFS, 40.6, 53.2, 12), (paper_irfs, 42.9, 53.0, 11))
        @test share(irfs, 8, :eta_a, :eta_w) ≈ two_shocks atol = 0.05
        @test share(irfs, 8, :eta_a, :eta_w, :eta_p) ≈ three_shocks atol = 0.05
        @test findfirst(h -> share(irfs, h, :eta_a, :eta_w) > 50, 1:99) == first_above_half
    end
end

@testset "Smets and Wouters: convergence of the chains" begin
    @test all(<(1.05), POSTERIOR.r_hat)
    @test all(0.15 .< read_results("mh_chains.csv").acceptance_rate .< 0.45)
end

@testset "Smets and Wouters: the estimates against the paper" begin
    @test PUBLISHED.parameter == POSTERIOR.parameter
    # The two intervals overlap for every parameter, although the data have been revised, and
    # our mean is inside the published interval.
    @test all(POSTERIOR.p05 .< PUBLISHED.p95 .&& POSTERIOR.p95 .> PUBLISHED.p05)
    @test all(PUBLISHED.p05 .<= round.(POSTERIOR.mean; digits = 2) .<= PUBLISHED.p95)
end

end
