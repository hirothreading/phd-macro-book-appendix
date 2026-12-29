# Welfare losses in the New Keynesian model with sticky prices and wages when only technology
# shocks hit the economy, under the interest rate rule and under three targeting rules.

using LinearAlgebra

include("model.jl")

"The slopes λp and λw of the Phillips curves in the real wage gap, and κ = (σ+φ)λp."
function phillips_curve_slopes(p::StickyWageParameters)
    (; ϵw, ϕp, ϕw, β, σ, φ) = p
    λp = (1 - ϕp) * (1 - ϕp * β) / ϕp
    λw = (1 - ϕw) * (1 - ϕw * β) / (ϕw * (1 + ϵw * φ))
    return (; λp, λw, κ = (σ + φ) * λp, κw = (σ + φ) * λw)
end

"The weights on the output gap, price inflation and wage inflation in the loss function."
function loss_weights(p::StickyWageParameters)
    (; λp, λw, κ) = phillips_curve_slopes(p)
    return (; y_gap = κ / p.ϵp, π = 1.0, πw = λp / λw * p.ϵw / p.ϵp)
end

"""
The unconditional variances of the output gap, price inflation and wage inflation when the
standard deviation of the technology shock is `sd`. The covariance matrix Σ of the states
solves Σ = MΣM' + sd²H₀H₀', which is a linear system in the elements of Σ.
"""
function variances(model::SolvedModel, sd::Real)
    (; Φ, Ψ, M) = model.solution
    H0 = [name == :a ? 1.0 : 0.0 for name in model.states]
    Σ = reshape((I - kron(M, M)) \ vec(sd^2 * H0 * H0'), size(M))
    all_variables = [Φ; I(length(H0)); Ψ]
    function variance(name)
        k = findfirst(==(name), model.names)
        return isnothing(k) ? 0.0 : dot(all_variables[k, :], Σ, all_variables[k, :])
    end
    return (; y_gap = variance(:y_gap), π = variance(:π), πw = variance(:πw))
end

# Under a targeting rule the target variable is always zero. The dynamic IS equation then only
# gives the interest rate that achieves this, which the loss does not depend on.

taylor_rule(p, sd) = variances(solve_sticky_wage_model(p), sd)

wage_inflation_targeting(p, sd) =
    variances(solve_equations(private_sector(p); jumps = [:π], states = [:w_lag, :a],
                              always_zero = [:πw]), sd)

gap_targeting(p, sd) =
    variances(solve_equations(private_sector(p); jumps = [:π, :πw], states = [:w_lag, :a],
                              always_zero = [:y_gap]), sd)

"""
With zero price inflation the real wage is equal to technology at every date, so that
πwₜ = aₜ - aₜ₋₁. The wage Phillips curve then gives the output gap, (πwₜ - βEₜπwₜ₊₁)/κw. Both
depend only on aₜ₋₁ and the shock.
"""
function price_inflation_targeting(p, sd)
    (; β, ρa) = p
    (; κw) = phillips_curve_slopes(p)
    var_a = sd^2 / (1 - ρa^2)
    return (; y_gap = (((1 - ρa) * (1 - β * ρa))^2 * var_a + (1 + β * (1 - ρa))^2 * sd^2) / κw^2,
            π = 0.0,
            πw = (1 - ρa)^2 * var_a + sd^2)
end

"The expected loss in a single period: half the weighted sum of the variances."
function period_loss(p::StickyWageParameters, var)
    weights = loss_weights(p)
    return (weights.y_gap * var.y_gap + weights.π * var.π + weights.πw * var.πw) / 2
end
