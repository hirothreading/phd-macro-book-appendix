# The three-equation New Keynesian model with a Taylor-type rule of the chapter on determinacy
# in the New Keynesian model: for which responses of the interest rate to
# inflation and the output gap gensys finds a stable solution, and only one.

include(joinpath(@__DIR__, "..", "gensys_model.jl"))

function nk_determinacy_model(ϕ_π, ϕ_y; β = 0.99, σ = 1.0, φ = 1.0, ϕ = 0.75)
    κ = (1 - ϕ) * (1 - ϕ * β) / ϕ * (σ + φ)         # slope of the Phillips curve
    model = GensysModel([:y_gap, :pi, :i, :Ey, :Eπ]; shocks = [:U, :RF])
    (; y_gap, pi, i, Ey, Eπ) = variables(model)

    equation!(model, y_gap - Ey + (i - Eπ) / σ; shock = :RF => 1 / σ)   # dynamic IS equation
    equation!(model, pi - β * Eπ - κ * y_gap; shock = :U => 1)          # Phillips curve
    equation!(model, i - ϕ_π * pi - ϕ_y * y_gap; shock = :RF => 1)      # Taylor-type rule
    expectation!(model, Ey, y_gap)                                      # Ey is Eₜỹₜ₊₁
    expectation!(model, Eπ, pi)                                         # Eπ is Eₜπₜ₊₁
    return model
end

"""
The file of `results/`: one row for each pair of responses on a grid over the square of the
figure, and for each ϕ_y two more pairs 0.0001 below and above the boundary of the chapter,
ϕ_π + (1 - β)ϕ_y / κ = 1.
"""
function results(; β = 0.99, σ = 1.0, φ = 1.0, ϕ = 0.75)
    κ = (1 - ϕ) * (1 - ϕ * β) / ϕ * (σ + φ)
    region = DataFrame(ϕ_y = Float64[], ϕ_π = Float64[], exists = Bool[], unique = Bool[])
    for ϕ_y in 0:0.1:2
        boundary = 1 - (1 - β) * ϕ_y / κ
        for ϕ_π in sort([0.005:0.01:2; boundary - 1e-4; boundary + 1e-4])
            exists, unique = existence_uniqueness(nk_determinacy_model(ϕ_π, ϕ_y; β, σ, φ, ϕ))
            push!(region, (ϕ_y, ϕ_π, exists, unique))
        end
    end
    return ["determinacy_region.csv" => region]
end
