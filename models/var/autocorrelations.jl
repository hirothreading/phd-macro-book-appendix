# The autocorrelations that a vector autoregression implies. svar.jl has the model and its
# estimation, in which the variables can have different numbers of lags.

include("svar.jl")

"""
    companion_matrix(var) -> Matrix

The matrix F that writes the VAR with p lags as a VAR with one lag in (Zₜ, ..., Zₜ₋ₚ₊₁). The VAR
is stationary if all eigenvalues of F are inside the unit circle.
"""
function companion_matrix(var::VAR)
    n, p = size(var.Σ, 1), length(var.B)
    return [reduce(hcat, var.B); I(n * (p - 1)) zeros(n * (p - 1), n)]
end

"""
    autocorrelations(var; max_lag) -> Array

The autocorrelation function that the VAR implies. Element [k+1, i, j] is the correlation of
variable i with variable j lagged k periods, for k = 0, ..., `max_lag`.

The covariance matrix Γ₀ of (Zₜ, ..., Zₜ₋ₚ₊₁) solves Γ₀ = FΓ₀F' + Ω, where F is the companion matrix
and Ω has Σ in its first block, and the covariance with lag k is FᵏΓ₀. It exists only if the VAR
is stationary.
"""
function autocorrelations(var::VAR; max_lag::Integer)
    F = companion_matrix(var)
    maximum(abs, eigvals(F)) < 1 || error("The VAR is not stationary.")
    n = size(var.Σ, 1)
    Ω = zeros(size(F))
    Ω[1:n, 1:n] = var.Σ
    Γ = reshape((I - kron(F, F)) \ vec(Ω), size(F))

    sd = sqrt.(diag(Γ)[1:n])
    result = zeros(max_lag + 1, n, n)
    for k in 0:max_lag
        result[k+1, :, :] = Γ[1:n, 1:n] ./ (sd * sd')
        Γ = F * Γ
    end
    return result
end
