# The solution of a linear rational expectations model with the method of Blanchard and Kahn
# (1980). The model is EₜXₜ₊₁ = B Xₜ, where Xₜ stacks the n jump variables X₁ₜ and the state
# variables X₂ₜ (predetermined or exogenous), in this order. The code needs LinearAlgebra.

"An eigenvalue counts as unstable if its modulus is above this. A unit root is not explosive."
const UNSTABLE_ABOVE = 1 + 1e-8

"""
    determinacy(eigenvalues, n_jump) -> Symbol

The Blanchard-Kahn condition: compare the number of unstable eigenvalues, U, with the number
of jump variables, n. Returns `:unique` if U = n, `:indeterminate` if U < n (infinitely many
stable solutions) and `:no_solution` if U > n (no stable solution).
"""
function determinacy(eigenvalues, n_jump::Integer)
    n_unstable = count(λ -> abs(λ) > UNSTABLE_ABOVE, eigenvalues)
    n_unstable == n_jump && return :unique
    return n_unstable < n_jump ? :indeterminate : :no_solution
end

"""
    blanchard_kahn(B; n_jump) -> (; Φ, M, eigenvalues, P_inv)

The policy function, X₁ₜ = Φ X₂ₜ, and the law of motion of the states, EₜX₂ₜ₊₁ = M X₂ₜ. Also
returns the eigenvalues of B, from the smallest to the largest modulus, and P⁻¹, the inverse of
the matrix of eigenvectors in the same order.

The unstable part of Zₜ = P⁻¹Xₜ has to be zero, which gives the jumps as a function of the
states: X₁ₜ = -G₂₁⁻¹G₂₂X₂ₜ, where [G₂₁ G₂₂] are the rows of P⁻¹ that belong to the unstable
eigenvalues. Stops with an error if there is no stable solution or more than one.
"""
function blanchard_kahn(B::AbstractMatrix; n_jump::Integer)
    F = eigen(Matrix{Float64}(B); sortby = abs)
    check_blanchard_kahn(F.values, n_jump)
    cond(F.vectors) < 1e12 || error("B does not have a full set of eigenvectors.")
    P_inv = inv(F.vectors)

    jumps, states = 1:n_jump, n_jump+1:size(B, 1)
    unstable = length(states)+1:size(B, 1)      # the last n rows, because U = n
    G21, G22 = P_inv[unstable, jumps], P_inv[unstable, states]
    rank(G21) == n_jump || error("G₂₁ does not have full rank: the stability condition " *
                                 "does not determine the jump variables.")
    # Complex eigenvalues come in conjugate pairs, so the solution is real.
    Φ = real(-G21 \ G22)
    M = B[states, jumps] * Φ + B[states, states]
    return (; Φ, M, eigenvalues = F.values, P_inv)
end

function check_blanchard_kahn(eigenvalues, n_jump)
    outcome = determinacy(eigenvalues, n_jump)
    outcome == :unique && return
    n_unstable = count(λ -> abs(λ) > UNSTABLE_ABOVE, eigenvalues)
    meaning = outcome == :indeterminate ?
        "indeterminacy: there are infinitely many stable solutions" :
        "there is no stable solution"
    error("The Blanchard-Kahn condition fails, $meaning. Unstable eigenvalues: $n_unstable. " *
          "Jump variables: $n_jump. Moduli: $(join(round.(abs.(eigenvalues); digits = 4), ", ")).")
end
