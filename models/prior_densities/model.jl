# The normal, gamma and beta densities, which are common priors in the Bayesian estimation of
# DSGE models.

"The density of the normal distribution with mean μ and variance σ²."
normal_density(x; μ, σ²) = exp(-(x - μ)^2 / 2σ²) / sqrt(2π * σ²)

"The density of the gamma distribution with shape k and scale θ, for x > 0. The mean is kθ."
gamma_density(x; k, θ) = x^(k - 1) * exp(-x / θ) / (gamma_function(k) * θ^k)

"The density of the beta distribution with parameters α and β, for 0 < x < 1. The mean is α/(α+β)."
beta_density(x; α, β) =
    gamma_function(α + β) / (gamma_function(α) * gamma_function(β)) * x^(α - 1) * (1 - x)^(β - 1)

"""
The gamma function Γ(z) for z = 1/2, 1, 3/2, 2, ... It follows from Γ(1/2) = √π, Γ(1) = 1 and
Γ(z) = (z-1)Γ(z-1).
"""
function gamma_function(z)
    z > 0 && isinteger(2z) || error("gamma_function needs a positive multiple of 1/2, not $z.")
    z == 1 // 2 && return sqrt(π)
    z == 1 && return 1.0
    return (z - 1) * gamma_function(z - 1)
end
