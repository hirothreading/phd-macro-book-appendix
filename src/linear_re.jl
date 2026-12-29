# Linear rational expectations models: the solution, with or without static variables, impulse
# responses and simulation. The method is that of Blanchard and Kahn (1980), in
# blanchard_kahn.jl. The names of the matrices are those of the chapter on solving DSGE models.

"""
    LinearSolution

The solution of a linear rational expectations model with n jump variables X₁, m state
variables X₂ and q static variables Q (q = 0 if the model has none):

    X₁ₜ = Φ X₂ₜ                 the policy function
    Qₜ  = Ψ X₂ₜ                 the static variables
    X₂ₜ = M X₂ₜ₋₁ + H₀ εₜ       the law of motion of the states

`Φ` is n×m, `Ψ` is q×m and `M` is m×m. `Ψ` is Ψ₁₁Φ + Ψ₁₂ in the chapter's notation: the
policy function is already substituted in. The solution does not depend on H₀, so H₀ is an
argument of `simulate`. The other fields are what the solution was computed from: `B`, the
eigenvalues of `B` from the smallest to the largest modulus, and `P⁻¹` (field `P_inv`), the
inverse of the matrix of eigenvectors in the same order.
"""
struct LinearSolution
    Φ::Matrix{Float64}
    Ψ::Matrix{Float64}
    M::Matrix{Float64}
    B::Matrix{Float64}
    eigenvalues::Vector
    P_inv::Matrix
end

"""
    solve_linear_re(B; n_jump) -> LinearSolution

Solve EₜXₜ₊₁ = B Xₜ, where the first `n_jump` elements of X are the jump variables and the
others are the states (predetermined or exogenous variables). Stops with an error if there is
no stable solution or more than one.
"""
function solve_linear_re(B::AbstractMatrix; n_jump::Integer)
    size(B, 1) == size(B, 2) || error("B has to be square; it is $(join(size(B), "×")).")
    0 < n_jump < size(B, 1) || error("The model needs at least one jump and one state variable.")
    (; Φ, M, eigenvalues, P_inv) = blanchard_kahn(B; n_jump)
    return LinearSolution(Φ, zeros(0, size(M, 1)), M, B, eigenvalues, P_inv)
end

"""
    solve_linear_re(A0, D0; n_jump, n_state) -> LinearSolution

Solve A₀EₜWₜ₊₁ = D₀Wₜ, where W stacks the `n_jump` jump variables, the `n_state` states and
then the static variables, in this order. The equations of the static variables come last.
They hold within the period, so their rows of A₀ are zero, which makes A₀ singular.

`eliminate_static` removes the static variables, and the method for EₜXₜ₊₁ = B Xₜ does the rest.
"""
function solve_linear_re(A0::AbstractMatrix, D0::AbstractMatrix; n_jump::Integer, n_state::Integer)
    B, Ψ = eliminate_static(A0, D0; n_dynamic = n_jump + n_state)
    solution = solve_linear_re(B; n_jump)
    Ψ11, Ψ12 = Ψ[:, 1:n_jump], Ψ[:, n_jump+1:end]
    return LinearSolution(solution.Φ, Ψ11 * solution.Φ + Ψ12, solution.M, solution.B,
                          solution.eigenvalues, solution.P_inv)
end

"""
    eliminate_static(A0, D0; n_dynamic) -> (; B, Ψ)

Reduce A₀EₜWₜ₊₁ = D₀Wₜ to EₜXₜ₊₁ = B Xₜ. X is the first `n_dynamic` elements of W (jumps and
states) and Q the others (static variables). The last rows, 0 = D₂₁Xₜ + D₂₂Qₜ, give Qₜ = ΨXₜ
with Ψ = -D₂₂⁻¹D₂₁. Substituting this into the first rows gives

    B = (A₁₁ + A₁₂Ψ)⁻¹(D₁₁ + D₁₂Ψ).
"""
function eliminate_static(A0::AbstractMatrix, D0::AbstractMatrix; n_dynamic::Integer)
    size(A0) == size(D0) == (size(A0, 1), size(A0, 1)) ||
        error("A₀ and D₀ have to be square and of the same size.")
    dynamic, static = 1:n_dynamic, n_dynamic+1:size(A0, 1)
    iszero(A0[static, :]) || error("The last $(length(static)) rows of A₀ have to be zero: " *
        "an equation with an expectation is not static. Substitute it out first.")

    D22 = D0[static, static]
    rank(D22) == length(static) || error("D₂₂ is singular: the static equations do not " *
                                         "determine the static variables.")
    Ψ = -D22 \ D0[static, dynamic]
    left = A0[dynamic, dynamic] + A0[dynamic, static] * Ψ
    right = D0[dynamic, dynamic] + D0[dynamic, static] * Ψ
    rank(left) == n_dynamic || error("A₁₁ - A₁₂D₂₂⁻¹D₂₁ is singular: a jump or state " *
        "variable is static in this model. Move it to the static variables.")
    return (; B = left \ right, Ψ)
end

"""
    impulse_responses(solution, impulse; periods = 20) -> Matrix

Responses when the states are `impulse` in period 0 and no shock follows. For a shock ε in
period 0, `impulse` is H₀ε. With predetermined states away from zero in `impulse`, the result
is the expected transition to the steady state.

Row t+1 of the result is period t, for t = 0, ..., `periods`. The columns are the variables
in the order of the model: jumps, states, static variables.

The states follow X₂ₜ₊₁ = M X₂ₜ. Iterating on Xₜ₊₁ = B Xₜ instead would be the same in exact
arithmetic, but B has explosive roots that magnify rounding errors.
"""
impulse_responses(solution::LinearSolution, impulse::AbstractVector; periods::Integer = 20) =
    simulate(solution, zeros(length(impulse), 1), zeros(1, periods); initial_state = impulse)

"""
    simulate(solution, H0, shocks; initial_state = zeros(m)) -> Matrix

Simulate X₂ₜ = M X₂ₜ₋₁ + H₀εₜ and the variables that depend on it. `H0` is m×k and `shocks` is
k×T: column t holds the k shocks of period t. The states are `initial_state` in period 0.

The result has T + 1 rows, for the periods 0 to T, and one column for each variable in the
order of the model: jumps, states, static variables.
"""
function simulate(solution::LinearSolution, H0::AbstractVecOrMat, shocks::AbstractMatrix;
                  initial_state::AbstractVector = zeros(size(solution.M, 1)))
    states = zeros(size(solution.M, 1), size(shocks, 2) + 1)
    states[:, 1] = initial_state
    innovations = H0 * shocks
    for t in axes(shocks, 2)
        states[:, t+1] = solution.M * states[:, t] + innovations[:, t]
    end
    return permutedims([solution.Φ * states; states; solution.Ψ * states])
end
