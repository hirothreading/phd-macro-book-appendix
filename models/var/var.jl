# Vector autoregressions with VARToolbox.jl, the Julia version of Ambrogio Cesa-Bianchi's VAR
# Toolbox: impulse responses and bootstrap bands. A VAR with a constant and p lags is estimated with
#     var, _ = VARmodel(data, p)

using Random
using VARToolbox: VARmodel, VARoption, VARir, @set

"""
    responses(var, identification; periods) -> Array

The responses to shocks of one standard deviation. Element [h+1, i, j] is the response of
variable i to shock j after h periods, for h = 0, ..., `periods`. `identification` is "short" if a
shock does not affect the variables ordered before it within the period, and "long" if it does not
affect them in the long run.
"""
function responses(var, identification; periods::Integer)
    options = VARoption()
    options = @set options.ident = identification
    options = @set options.nsteps = periods + 1
    return first(VARir(var, options))
end

"""
    bootstrap_responses(var, identification; periods, draws = 500, seed = 1) -> Array

Responses in `draws` artificial samples, for confidence bands. The last dimension is the draw,
and the others are those of `responses`. Each sample starts from the first observations of the
data, follows the estimated VAR, and draws its residuals from the estimated ones with
replacement. The VAR is then estimated and identified again on the artificial sample.
"""
function bootstrap_responses(var, identification; periods::Integer, draws::Integer = 500,
                             seed::Integer = 1)
    rng = Xoshiro(seed)
    p = var.nlag
    results = zeros(periods + 1, var.nvar, var.nvar, draws)
    for draw in 1:draws
        sample = copy(var.ENDO)
        for t in p+1:size(sample, 1)
            residual = var.resid[rand(rng, axes(var.resid, 1)), :]
            regressors = [1; [sample[t-l, j] for l in 1:p for j in 1:var.nvar]]
            sample[t, :] = var.F * regressors + residual
        end
        artificial, _ = VARmodel(sample, p)
        results[:, :, :, draw] = responses(artificial, identification; periods)
    end
    return results
end

"""
    percentile_band(draws; coverage = 0.95) -> (; lower, upper)

The range that holds the middle `coverage` of the draws. The draws are the last dimension.
With 500 draws and 95 percent it runs from the 12th lowest to the 12th highest.
"""
function percentile_band(draws::AbstractArray; coverage::Real = 0.95)
    n_draws = size(draws, ndims(draws))
    outside = floor(Int, n_draws * (1 - coverage) / 2 + 1e-9)
    order = sort(draws; dims = ndims(draws))
    return (; lower = selectdim(order, ndims(draws), max(outside, 1)),
            upper = selectdim(order, ndims(draws), n_draws + 1 - max(outside, 1)))
end

"""
    standard_error_band(estimate, draws; width) -> (; lower, upper)

`estimate` plus and minus `width` standard errors. The standard error is the standard deviation
across the draws, which are the last dimension.
"""
function standard_error_band(estimate::AbstractArray, draws::AbstractArray; width::Real)
    dimension = ndims(draws)
    n_draws = size(draws, dimension)
    deviations = draws .- sum(draws; dims = dimension) / n_draws
    variance = dropdims(sum(abs2, deviations; dims = dimension); dims = dimension) / (n_draws - 1)
    return (; lower = estimate - width * sqrt.(variance), upper = estimate + width * sqrt.(variance))
end
