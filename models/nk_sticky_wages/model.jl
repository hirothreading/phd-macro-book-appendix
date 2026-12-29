# The New Keynesian model with sticky prices and sticky wages: the log-linearised equations, their
# solution for any degree of price and wage stickiness, and impulse responses.

using BookCode

"The calibration of the chapter. Rates are quarterly."
Base.@kwdef struct StickyWageParameters
    ϵp::Float64 = 10        # elasticity of substitution between goods
    ϵw::Float64 = 10        # elasticity of substitution between types of labour
    ϕp::Float64 = 0.75      # Calvo parameter for prices; 0 means flexible prices
    ϕw::Float64 = 0.75      # Calvo parameter for wages; 0 means flexible wages
    β::Float64 = 0.99       # discount factor
    σ::Float64 = 1          # coefficient of relative risk aversion
    φ::Float64 = 1          # inverse Frisch elasticity of labour supply
    ρa::Float64 = 0.95      # persistence of technology
    ρi::Float64 = 0.8       # interest rate smoothing
    ϕπ::Float64 = 1.5       # response of the interest rate to inflation
end

"The three cases that the chapter compares."
const REGIMES = [
    "Prices and wages sticky" => StickyWageParameters(),
    "Only prices sticky" => StickyWageParameters(ϕw = 0),
    "Only wages sticky" => StickyWageParameters(ϕp = 0),
]

"Standard deviations of the shocks, in percent: they are the sizes of the impulses."
const TECHNOLOGY_SHOCK_SD = 1.0
const INTEREST_RATE_SHOCK_SD = 0.25

# Each equation is `future => current` and means Eₜ[future] = current. Both sides list the
# variables with their coefficients. An equation without a future side holds within the period.

"""
The equations that hold whatever monetary policy does. The two Phillips curves are multiplied
through by ϕp and by ϕw(1+ϵwφ), so that they are also valid without rigidity: with ϕp = 0
the first one says that real marginal cost is constant, and with ϕw = 0 the second one says
that the wage markup is constant.
"""
function private_sector(p::StickyWageParameters)
    (; ϵw, ϕp, ϕw, β, σ, φ, ρa) = p
    return [
        # Phillips curves for prices and wages
        [:π => β * ϕp] => [:π => ϕp, :mc => -(1 - ϕp) * (1 - ϕp * β)],
        [:πw => β * ϕw * (1 + ϵw * φ)] =>
            [:πw => ϕw * (1 + ϵw * φ), :μw => (1 - ϕw) * (1 - ϕw * β)],
        # Next period's lagged real wage is the real wage of today
        [:w_lag => 1] => [:w => 1],
        # Technology
        [:a => 1] => [:a => ρa],
        # Real marginal cost, mc = w - a, and the price markup, μp = -mc
        [] => [:mc => -1, :w => 1, :a => -1],
        [] => [:μp => 1, :mc => 1],
        # Production, y = a + n
        [] => [:y => -1, :a => 1, :n => 1],
        # Marginal rate of substitution, mrs = φn + σy, and the wage markup, μw = w - mrs
        [] => [:mrs => -1, :n => φ, :y => σ],
        [] => [:μw => -1, :w => 1, :mrs => -1],
        # Wage inflation, πw = w - w_lag + π
        [] => [:πw => -1, :w => 1, :w_lag => -1, :π => 1],
        # The gap between output and natural output
        [] => [:y_gap => -1, :y => 1, :a => -(1 + φ) / (σ + φ)],
    ]
end

"""
The dynamic IS equation and the interest rate rule. The state `z` is the part of the rule that
does not depend on current inflation, zₜ = ρi iₜ₋₁ + εᵢₜ, so a shock to the interest rate is a
shock to `z`.
"""
function demand_and_policy(p::StickyWageParameters)
    (; σ, ρi, ϕπ) = p
    return [
        [:y => 1, :π => 1 / σ] => [:y => 1, :i => 1 / σ],
        [:z => 1] => [:i => ρi],
        [] => [:i => -1, :z => 1, :π => (1 - ρi) * ϕπ],
    ]
end

"A solved model. `names` lists all variables in the order of the solution: jumps, states, static."
struct SolvedModel
    names::Vector{Symbol}
    states::Vector{Symbol}
    solution::LinearSolution
end

"""
    solve_equations(equations; jumps, states, always_zero = Symbol[]) -> SolvedModel

Write the equations as A₀EₜWₜ₊₁ = D₀Wₜ and solve them. The variables that are neither jumps
nor states are static. A variable in `always_zero` is zero at every date and in every
expectation, so it is left out of all equations.
"""
function solve_equations(equations; jumps, states, always_zero = Symbol[])
    used = unique(first(term) for (future, current) in equations for term in [future; current])
    names = [jumps; states; setdiff(used, jumps, states, always_zero)]

    coefficients(side) = [sum(Float64[c for (name, c) in side if name == n]) for n in names]
    A0 = reduce(vcat, coefficients(future)' for (future, _) in equations)
    D0 = reduce(vcat, coefficients(current)' for (_, current) in equations)

    # The solver wants the equations without a future side last.
    order = sortperm([iszero(row) for row in eachrow(A0)])
    solution = solve_linear_re(A0[order, :], D0[order, :];
                               n_jump = length(jumps), n_state = length(states))
    return SolvedModel(names, states, solution)
end

"""
Solve the model with the interest rate rule. Price inflation is a jump variable only if prices
are sticky, and wage inflation only if wages are sticky. Without the rigidity, the Phillips
curve holds within the period and the inflation rate is a static variable.
"""
function solve_sticky_wage_model(p::StickyWageParameters)
    jumps = [:y]
    p.ϕp > 0 && push!(jumps, :π)
    p.ϕw > 0 && push!(jumps, :πw)
    return solve_equations([private_sector(p); demand_and_policy(p)];
                           jumps, states = [:w_lag, :z, :a])
end

"""
    responses(p, shock, size; periods = 20) -> NamedTuple

Impulse responses of all variables, and of the real interest rate `r`, to a shock in period 0:
technology (`:a`) or the interest rate rule (`:z`). The responses have the unit of `size`.
"""
function responses(p::StickyWageParameters, shock::Symbol, size::Real; periods::Integer = 20)
    model = solve_sticky_wage_model(p)
    impulse = [name == shock ? float(size) : 0.0 for name in model.states]
    # One more period, because the real rate in the last period needs inflation in the next.
    paths = impulse_responses(model.solution, impulse; periods = periods + 1)
    path(name) = paths[:, findfirst(==(name), model.names)]

    # No shock follows, so expected inflation is the inflation of the next period.
    r = path(:i)[1:end-1] - path(:π)[2:end]
    return (; (name => path(name)[1:end-1] for name in model.names)..., r)
end
