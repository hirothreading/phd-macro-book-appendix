# The solver for linear rational expectations models, on models whose solution is known.

module TestLinearRE

using Test, BookCode, LinearAlgebra

"""
The log-linearised RBC model in the form A₀EₜWₜ₊₁ = D₀Wₜ, with
W = (Ĉ, K̂, Â, N̂, Ŷ, Î, ŵ, R̂). The matrices are entered as the chapter prints them.
"""
function rbc_matrices(; σ, β, δ, α, ρ)
    share = α * δ / (1 / β + δ - 1)      # Ī/Ȳ
    b = 1 - β * (1 - δ)
    A0 = zeros(8, 8)
    A0[1, 1], A0[1, 8] = 1, -1 / σ
    A0[2, 2] = A0[3, 3] = 1
    D0 = [1        0    0  0    0   0      0   0
          0        1-δ  0  0    0   δ      0   0
          0        0    ρ  0    0   0      0   0
          -σ       0    0  -1   1   0      0   0
          0        α    1  1-α  -1  0      0   0
          1-share  0    0  0    -1  share  0   0
          0        α    1  -α   0   0      -1  0
          0        -b   0  0    b   0      0   -1]
    return A0, D0
end

@testset "Closed form: log utility and full depreciation" begin
    # With σ = δ = 1 the growth model has the exact solution C = (1-αβ)AK^α, K′ = αβAK^α.
    # In log deviations: Ĉ = αK̂ + Â and K̂′ = αK̂ + Â.
    α, β, ρ = 0.33, 0.95, 0.9
    C_K = 1 / (α * β) - 1
    B = [1-C_K*(α-1)  (α-1)/β  ρ+(α-1)/(α*β)
         -C_K         1/β      1/(α*β)
         0            0        ρ]
    solution = solve_linear_re(B; n_jump = 1)
    @test solution.eigenvalues ≈ [α, ρ, 1 / (α * β)]
    @test solution.Φ ≈ [α 1]
    @test solution.M ≈ [α 1; 0 ρ]

    # After a TFP shock: K̂ₜ = α^(t-1) + α^(t-2)ρ + ... + ρ^(t-1).
    W = impulse_responses(solution, [0.0, 1.0]; periods = 30)
    capital = [sum(α^(t - 1 - s) * ρ^s for s in 0:t-1; init = 0.0) for t in 0:30]
    @test size(W) == (31, 3)
    @test W[:, 2] ≈ capital
    @test W[:, 3] ≈ ρ .^ (0:30)
    @test W[:, 1] ≈ α * W[:, 2] + W[:, 3]
end

@testset "Two jump variables: New Keynesian model" begin
    # x = E x′ - (φπ π + v - E π′)/σ, π = βE π′ + κx, v′ = ρv. Undetermined coefficients:
    # x = -(1-βρ)Λv and π = -κΛv, with Λ = 1/((1-βρ)σ(1-ρ) + κ(φπ-ρ)).
    β, κ, σ, ρ = 0.99, 0.1, 1.5, 0.5
    left = [1 1/σ 0; 0 β 0; 0 0 1]
    system(φπ) = left \ [1 φπ/σ 1/σ; -κ 1 0; 0 0 ρ]
    φπ = 1.5
    Λ = 1 / ((1 - β * ρ) * σ * (1 - ρ) + κ * (φπ - ρ))
    @test solve_linear_re(system(φπ); n_jump = 2).Φ ≈ [-(1 - β * ρ) * Λ; -κ * Λ;;]

    # The Taylor principle: with φπ < 1 there are too few unstable eigenvalues.
    @test determinacy(eigvals(system(1.5)), 2) == :unique
    @test determinacy(eigvals(system(0.9)), 2) == :indeterminate
    @test_throws "indeterminacy" solve_linear_re(system(0.9); n_jump = 2)
end

@testset "Blanchard-Kahn condition" begin
    @test determinacy([0.5, 1.5], 1) == :unique
    @test determinacy([0.5, 0.9], 1) == :indeterminate
    @test determinacy([1.2, 1.5], 1) == :no_solution
    @test determinacy([1.0, 1.5], 1) == :unique                       # a unit root
    @test determinacy([0.3, 1.2 + 0.5im, 1.2 - 0.5im], 2) == :unique  # moduli above 1
    @test_throws "infinitely many" solve_linear_re([0.5 0.1; 0.0 0.9]; n_jump = 1)
    @test_throws "no stable solution" solve_linear_re([1.5 0.1; 0.0 1.2]; n_jump = 1)
    # The right number of unstable eigenvalues, but the unstable root belongs to the state.
    @test_throws "full rank" solve_linear_re([0.5 0.0; 0.0 1.5]; n_jump = 1)
    # Two states that are lags of each other: B cannot be diagonalised.
    @test_throws "full set of eigenvectors" solve_linear_re([2 0 -2; 0 0 0; 0 1 0]; n_jump = 1)
end

@testset "Complex eigenvalues" begin
    # States that oscillate, and a jump variable x = 0.5E x′ + s₁.
    rotation = 0.9 * [cos(1) -sin(1); sin(1) cos(1)]
    solution = solve_linear_re([2 -2 0; zeros(2) rotation]; n_jump = 1)
    @test solution.M ≈ rotation
    @test solution.Φ ≈ [1 0] / (I - 0.5 * rotation)
end

@testset "Static variables: the RBC model" begin
    A0, D0 = rbc_matrices(; σ = 1.0, β = 0.95, δ = 0.1, α = 0.33, ρ = 0.95)
    solution = solve_linear_re(A0, D0; n_jump = 1, n_state = 2)

    # The solution satisfies all eight equations for any value of the states.
    W = [solution.Φ; I(2); solution.Ψ]
    @test A0 * W * solution.M ≈ D0 * W

    # The finite generalised eigenvalues of (D₀, A₀) are the eigenvalues of B.
    generalised = filter(λ -> abs(λ) < 1e6, eigvals(D0, A0))
    @test sort(real(generalised)) ≈ solution.eigenvalues
    @test maximum(abs, imag(generalised)) < 1e-8

    # The system of the chapter, Wₜ = F X₂ₜ₋₁ + J εₜ, gives the same simulation.
    H0, shocks = [0.0, 1.0], [0.5 -1.0 0.3 0.0]
    path = simulate(solution, H0, shocks; initial_state = [-0.1, 0.0])
    F, J = W * solution.M, W * H0
    @test size(path) == (5, 8)
    for t in 1:4
        @test path[t+1, :] ≈ F * path[t, 2:3] + J * shocks[t]
    end

    @test_throws "rows of A₀" solve_linear_re(A0 + I, D0; n_jump = 1, n_state = 2)
    without_wage = copy(D0)
    without_wage[7, 7] = 0
    @test_throws "D₂₂ is singular" solve_linear_re(A0, without_wage; n_jump = 1, n_state = 2)
end

end
