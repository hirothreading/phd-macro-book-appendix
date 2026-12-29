# Structural vector autoregressions: estimation, and identification with a short-run or a long-run
# restriction. With p lags the model is
#     Zₜ = c + B₁Zₜ₋₁ + ... + BₚZₜ₋ₚ + eₜ,    eₜ = Cεₜ,    E[eₜeₜ'] = Σ = CC',
# where the structural shocks εₜ are uncorrelated and have unit variance.

using LinearAlgebra

"""
An estimated VAR. `B[l]` has the coefficients on lag l, `data` one row for each period, and
`residuals` the eₜ of the periods after the first p. `lags` is the number of lags of each variable.
"""
struct VAR
    c::Vector{Float64}
    B::Vector{Matrix{Float64}}
    Σ::Matrix{Float64}
    residuals::Matrix{Float64}
    data::Matrix{Float64}
    lags::Vector{Int}
end

"""
Estimate every equation by ordinary least squares, with a constant. `data` has one column for each
variable, and `lags` is the number of lags, or a vector with the number for each variable. Σ is the
sum of the outer products of the residuals divided by the degrees of freedom: the number of
observations (without the first p) less the number of coefficients in one equation.
"""
function estimate_var(data::AbstractMatrix; lags)
    T, n = size(data)
    lags = lags isa Integer ? fill(lags, n) : lags
    p = maximum(lags)
    regressors = [(l, j) for l in 1:p for j in 1:n if l <= lags[j]]

    X = [ones(T - p) reduce(hcat, [data[p+1-l:T-l, j] for (l, j) in regressors])]
    Y = data[p+1:T, :]
    coefficients = X \ Y
    residuals = Y - X * coefficients

    B = [zeros(n, n) for _ in 1:p]
    for (k, (l, j)) in enumerate(regressors)
        B[l][:, j] = coefficients[k+1, :]
    end
    Σ = residuals' * residuals / (size(X, 1) - size(X, 2))
    return VAR(coefficients[1, :], B, Symmetric(Σ), residuals, data, lags)
end

"""
The impact matrix C under a short-run restriction: C is lower triangular, so a shock does not
affect the variables ordered before it within the period. C is the Cholesky factor of Σ.
"""
recursive_identification(var::VAR) = Matrix(cholesky(Symmetric(var.Σ)).L)

"""
The impact matrix C under a long-run restriction (Blanchard and Quah, 1989). With B the sum of
the lag matrices, B₁ + ... + Bₚ, the long-run effects of the shocks are D = (I - B)⁻¹C. If D is
lower triangular, it is the Cholesky factor of (I - B)⁻¹Σ((I - B)⁻¹)', and C = (I - B)D.
"""
function long_run_identification(var::VAR)
    I_minus_B = I - sum(var.B)
    D = cholesky(Symmetric(I_minus_B \ var.Σ / I_minus_B')).L
    return I_minus_B * D
end
