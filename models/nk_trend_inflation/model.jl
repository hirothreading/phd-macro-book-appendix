# The steady state of the Calvo model with trend inflation, as a function of steady-state
# inflation. Inflation is a net rate per quarter: 0.01 is one percent.

"Parameters, with the values the book uses."
@kwdef struct CalvoParameters
    ϵ::Float64 = 10.0    # elasticity of substitution between varieties
    ϕ::Float64 = 0.75    # probability that a firm cannot change its price
    β::Float64 = 0.99    # discount factor
end

"""
    steady_state(π̄, p) -> (; reset_inflation, dispersion, marginal_cost, markup)

Steady-state reset price inflation π̄#, price dispersion v̄ᵖ, real marginal cost and the price
markup, 1/m̄c̄, when inflation is π̄. The steady state exists if ϕ(1+π̄)^ϵ < 1, so that price
dispersion is finite, and if some firms can keep up with inflation, (1+π̄)^(1-ϵ) > ϕ.
"""
function steady_state(π̄, p::CalvoParameters)
    (; ϵ, ϕ, β) = p
    Π = 1 + π̄
    ϕ * Π^ϵ < 1 && Π^(1 - ϵ) > ϕ || error("There is no steady state with inflation of $π̄.")
    Π_reset = ((Π^(1 - ϵ) - ϕ) / (1 - ϕ))^(1 / (1 - ϵ))
    dispersion = (1 - ϕ) * (Π / Π_reset)^ϵ / (1 - ϕ * Π^ϵ)
    marginal_cost = Π_reset / Π * (ϵ - 1) / ϵ * (1 - ϕ * β * Π^ϵ) / (1 - ϕ * β * Π^(ϵ - 1))
    return (; reset_inflation = Π_reset - 1, dispersion, marginal_cost, markup = 1 / marginal_cost)
end
