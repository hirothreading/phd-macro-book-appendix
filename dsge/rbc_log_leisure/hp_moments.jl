# The theoretical moments of HP-filtered variables, from the solution xₜ = G xₜ₋₁ + H εₜ.
#
# At the frequency ω the spectral density of x is, up to the factor 1/2π,
#
#     f(ω) = M V M*,   M = (I - G exp(-iω))⁻¹ H,
#
# where V is the covariance matrix of ε and M* the conjugate transpose of M. The HP filter
# multiplies the component of x at that frequency by its gain,
#
#     h(ω) = 4λ(1 - cos ω)² / [1 + 4λ(1 - cos ω)²],
#
# so the filtered variables have the density h(ω)² f(ω). Their autocovariances are the integrals
# E[xₜ xₜ₋ⱼ'] = (1/2π) ∫ h(ω)² f(ω) exp(iωj) dω over a full circle. They are computed here as
# averages over equally spaced frequencies.

hp_gain(ω, λ) = 4λ * (1 - cos(ω))^2 / (1 + 4λ * (1 - cos(ω))^2)

"""
    hp_autocovariances(solution, lags; λ = 1600, points = 512) -> Vector of matrices

The autocovariance matrices of the HP-filtered variables at the given lags. Element (a, b) at
lag j is the covariance of variable a in period t with variable b in period t-j. The shocks
have variance 1. `points` is the number of frequencies; Dynare uses 512.
"""
function hp_autocovariances(solution::Solution, lags; λ = 1600, points = 512)
    (; G, H) = solution
    Γ = [zeros(size(G)) for _ in lags]
    for ω in 2π * (0:points-1) / points
        M = (LinearAlgebra.I - G * cis(-ω)) \ H
        density = hp_gain(ω, λ)^2 * M * M'
        for (matrix, lag) in zip(Γ, lags)
            matrix .+= real(density * cis(ω * lag)) / points
        end
    end
    return Γ
end
