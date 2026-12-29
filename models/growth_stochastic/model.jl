# The stochastic growth model: the deterministic growth model with TFP shocks,
# ln Aₜ₊₁ = ρ ln Aₜ + ϵₜ₊₁, linearised. Parameters and steady state are those of the
# deterministic model.

using BookCode

include(joinpath("..", "growth_deterministic", "model.jl"))

"Persistence of TFP in the stochastic growth model."
const TFP_PERSISTENCE = 0.95

"The matrix B of EₜXₜ₊₁ = B Xₜ, with Xₜ = (Ĉₜ, K̂ₜ, Âₜ) in log deviations from the steady state."
function stochastic_system(p::GrowthParameters; ρ = TFP_PERSISTENCE)
    (; σ, β, α) = p
    (; rk, K, C) = steady_state(p)
    return [1-β*(α-1)*rk/σ*C/K  (α-1)*rk/σ  β*rk*(ρ+(α-1)*K^(α-1))/σ
            -C/K                1/β         K^(α-1)
            0                   0           ρ]
end

"H₀ in X₂ₜ = M X₂ₜ₋₁ + H₀ϵₜ: the shock moves TFP on impact and does not move capital."
const TFP_SHOCK = [0.0, 1.0]

"The Blanchard-Kahn solution. The jump variable is Ĉ and the states are K̂ and Â."
solve_stochastic_growth(p::GrowthParameters; ρ = TFP_PERSISTENCE) =
    solve_linear_re(stochastic_system(p; ρ); n_jump = 1)
