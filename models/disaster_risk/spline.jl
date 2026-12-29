# Cubic splines with their slope. The solution needs the slope for the first-order condition of
# investment, and a sensible value when capital leaves the grid.

using LinearAlgebra

"The natural cubic spline through (x, y). `x` is evenly spaced. See `cubic_spline`."
struct CubicSpline{X<:AbstractRange}
    x::X
    y::Vector{Float64}
    curvature::Vector{Float64}      # second derivatives at the points
end

"""
    cubic_spline(x, y) -> CubicSpline

The natural cubic spline through (x, y): `s(point)` is its value and `slope(s, point)` its
derivative. Outside the grid it continues as a straight line.
"""
function cubic_spline(x::AbstractRange, y)
    h, n = step(x), length(x)
    curvature = zeros(n)
    changes = [6 * (y[i-1] - 2y[i] + y[i+1]) / h^2 for i in 2:n-1]
    curvature[2:n-1] = SymTridiagonal(fill(4.0, n - 2), fill(1.0, n - 3)) \ changes
    return CubicSpline(x, collect(Float64, y), curvature)
end

"The interval of a point, and its distances from the two ends in units of the interval."
function locate(s::CubicSpline, point)
    h = step(s.x)
    i = clamp(floor(Int, (point - s.x[1]) / h) + 1, 1, length(s.x) - 1)
    right = (point - s.x[i]) / h
    return i, 1 - right, right
end

function (s::CubicSpline)(point)
    inside = clamp(point, s.x[1], s.x[end])
    i, left, right = locate(s, inside)
    value = left * s.y[i] + right * s.y[i+1] +
            step(s.x)^2 / 6 * ((left^3 - left) * s.curvature[i] +
                               (right^3 - right) * s.curvature[i+1])
    return point == inside ? value : value + slope(s, inside) * (point - inside)
end

function slope(s::CubicSpline, point)
    i, left, right = locate(s, clamp(point, s.x[1], s.x[end]))
    h = step(s.x)
    return (s.y[i+1] - s.y[i]) / h +
           h / 6 * ((3right^2 - 1) * s.curvature[i+1] - (3left^2 - 1) * s.curvature[i])
end
