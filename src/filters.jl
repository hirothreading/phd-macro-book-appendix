# Trends and cycles. Each function returns the named tuple (; trend, cycle).

"""
    hp_filter(y; λ = 1600) -> (; trend, cycle)

Two-sided Hodrick-Prescott filter. The trend τ minimises

    Σₜ (yₜ - τₜ)² + λ Σₜ [(τₜ₊₁ - τₜ) - (τₜ - τₜ₋₁)]²

over the whole sample, so the trend at date t uses observations after t. The solution is
τ = (I + λD'D)⁻¹y, where D takes second differences. The cycle is y - τ, in the units of
`y`. For a series in logs, 100 times the cycle is the deviation from trend in log points
(approximately percent), and the change in the trend is trend growth.

λ = 1600 is the usual value for quarterly data.
"""
function hp_filter(y::AbstractVector{<:Real}; λ::Real = 1600)
    T = length(y)
    D = zeros(T - 2, T)
    for t in 1:(T - 2)
        D[t, t:(t + 2)] .= (1, -2, 1)
    end
    trend = (I + λ * D' * D) \ y
    return (; trend, cycle = y - trend)
end

"""
    loglinear_trend(y) -> (; trend, cycle)

Fit ln yₜ = α + g t + uₜ by ordinary least squares, for `y` in levels. The trend is the
fitted value of ln yₜ, and the cycle is the residual uₜ. Both are in logs, so 100 times the
cycle is the deviation from trend in log points (approximately percent).
"""
function loglinear_trend(y::AbstractVector{<:Real})
    log_y = log.(y)
    regressors = [ones(length(y)) eachindex(y)]
    trend = regressors * (regressors \ log_y)
    return (; trend, cycle = log_y - trend)
end
