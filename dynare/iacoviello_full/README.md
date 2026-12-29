# Iacoviello (2005), extended model

"Financial Frictions": the extended model of the section "Collateral constraints and monetary policy
(Iacoviello, 2005)", solved from its nonlinear equilibrium conditions to first order. Patient
households lend to impatient households and to entrepreneurs, who borrow against their housing.
Entrepreneurs produce with housing, capital and labour, prices are sticky, debt is nominal, and
monetary policy follows a Taylor rule.

## Equations

`iacoviello_full.mod` has the 32 conditions of the chapter's subsection "Full set of equilibrium
conditions for the extended model", in the same order, and defines aggregate consumption. The
tags in the file name them. The digit in a name counts the primes of the chapter's symbol:

| In the file | In the chapter | |
| --- | --- | --- |
| `c`, `c1`, `c2` | c, c′, c″ | Consumption of entrepreneurs, patient and impatient households |
| `h`, `h1`, `h2` | h, h′, h″ | Their housing |
| `L1`, `L2`, `w1`, `w2` | L′, L″, w′, w″ | Labour and wages of the two households |
| `b`, `b2` | b, b″ | Debt of entrepreneurs and impatient households |
| `lambda`, `lambda2` | λ, λ″ | Multipliers on their borrowing constraints |
| `C` | C | Aggregate consumption, c + c′ + c″ |

R and π are gross quarterly rates, and K is capital at the end of the period.

The equations, in the notation above. Every household and entrepreneur has log utility in
consumption. The housing adjustment costs, which the file also has, are left out here because
the calibration sets them to zero, and ξ_k is the capital adjustment cost.

| Patient households | |
| --- | --- |
| Labour supply | w′/c′ = L′^(η-1) |
| Euler equation | 1/c′ = β E [R / (c′(+1) π(+1))] |
| Housing | q/c′ = j/h′ + β E [q(+1)/c′(+1)] |

| Impatient households | |
| --- | --- |
| Labour supply | w″/c″ = L″^(η-1) |
| Euler equation | 1/c″ = β″ E [R / (c″(+1) π(+1))] + λ″ R |
| Housing | q/c″ = j/h″ + β″ E [q(+1)/c″(+1)] + m″ λ″ E [q(+1) π(+1)] |
| Borrowing constraint | b″ = m″ E [q(+1) h″ π(+1)] / R |
| Budget constraint | b″ = c″ + q (h″ - h″(-1)) + R(-1) b″(-1)/π - w″L″ |

| Entrepreneurs | |
| --- | --- |
| Production | Y v^p = A K(-1)^μ h(-1)^υ L′^(α(1-μ-υ)) L″^((1-α)(1-μ-υ)) |
| Labour demand | w′ = α(1-μ-υ) Y v^p/(X L′), w″ = (1-α)(1-μ-υ) Y v^p/(X L″) |
| Euler equation | 1/c = γ E [R / (c(+1) π(+1))] + λ R |
| Housing | q/c = γ E [(υ Y(+1) v^p(+1)/(h X(+1)) + q(+1))/c(+1)] + m λ E [q(+1) π(+1)] |
| Investment | v = (1/c) [1 + (ψ/δ)(I/K(-1) - δ)] |
| Capital | v = γ E [((ψ/δ)(I(+1)/K - δ) I(+1)/K - (ψ/(2δ))(I(+1)/K - δ)^2)/c(+1)] |
| | + γ E [μ Y(+1) v^p(+1)/(c(+1) K X(+1)) + (1-δ) v(+1)] |
| Law of motion of capital | K = I + (1-δ) K(-1) |
| Borrowing constraint | b = m E [q(+1) h π(+1)] / R |
| Budget constraint | b = c + q (h - h(-1)) + R(-1) b(-1)/π + w′L′ + w″L″ + I + ξ_k - Y v^p/X |

| Prices, policy and markets | |
| --- | --- |
| Reset price | π* = ϵ/(ϵ - 1) z₁/z₂ |
| Auxiliary variables | z₁ = Y/X + θβ E [(c′/c′(+1)) π(+1)^ϵ z₁(+1)] |
| | z₂ = Y + θβ E [(c′/c′(+1)) π(+1)^(ϵ-1) z₂(+1)] |
| Evolution of the price level | 1 = θ π^(ϵ-1) + (1-θ) π*^(1-ϵ) |
| Price dispersion | v^p = (1-θ) π*^(-ϵ) + θ π^ϵ v^p(-1) |
| Taylor rule | R = R̄^(1-r_R) R(-1)^r_R [π(-1)^(1+r_π) (Y(-1)/Ȳ)^r_Y]^(1-r_R) e_R |
| Resource constraint | Y = c + c′ + c″ + I + ξ_k, with ξ_k = (ψ/(2δ)) (I/K(-1) - δ)^2 K(-1) |
| Housing market | H = h + h′ + h″ |
| Housing preference | j = (1-ρ_j) j̄ + ρ_j j(-1) + s_j ϵ_j |
| Productivity | A = (1-ρ_A) Ā + ρ_A A(-1) + s_A ϵ_A |

The steady state is the closed form in the chapter, with Y = 1 and H = 1. The level of
productivity follows from it.

## Calibration

The values are those given in the chapter, for a quarterly model.

| Calibrated | | | | | | | | | | | |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| β | γ | β″ | η | j | μ | υ | δ | ψ | ϕ_e = ϕ_h | X | θ |
| 0.99 | 0.98 | 0.95 | 1.01 | 0.1 | 0.3 | 0.03 | 0.03 | 2 | 0 | 1.05 | 0.75 |

The markup gives the elasticity of substitution between goods, ϵ = X/(X - 1) = 21.

| Estimated by Iacoviello (2005) | | | | | | |
| --- | --- | --- | --- | --- | --- | --- |
| α | m | m″ | ρ_j | r_R | r_π | r_Y |
| 0.64 | 0.89 | 0.55 | 0.85 | 0.73 | 0.27 | 0.13 |

| Shock | Standard deviation |
| --- | --- |
| Monetary policy, ln e_R | 0.29 percent, on a quarterly basis |
| Productivity, s_A | 2.24 percent of steady state |
| Housing preference, s_j | 24.89 percent of steady state |

## Run

`run_iacoviello_full` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).

| File in `results/` | Content |
| --- | --- |
| `steady_state.csv` | The steady state, in levels |
| `monetary_irfs.csv` | Responses to the monetary policy shock |
| `productivity_irfs.csv` | Responses to the productivity shock |
| `housing_irfs.csv` | Responses to the housing preference shock |

The responses run over 40 quarters, to a shock of one standard deviation in period 0. They are
in percent deviations from steady state, also those of the multipliers. For R and π these are
percentage points per quarter.

Each figure has the name of its file with `iacoviello_full_` in front. `irf_panels.jl` draws the
panels that the three figures share.

The figure for the housing preference shock multiplies the responses by one third. At the
estimated size λ would fall by 273 percent, so it would be negative. The solution assumes that
the borrowing constraint always binds, which needs a positive multiplier. At one third of the
size λ falls by 91 percent.

`../../test/test_iacoviello_full.jl` solves the equations log-linearised by hand in Julia and
checks that they give the same steady state and the same responses.

## Differences from the published version

- The persistence of productivity is ρ_A = 0.803. Iacoviello estimates 0.03.
- The marginal products use wholesale output, Y v^p. To first order this changes nothing.
- The capital Euler equation has the adjustment cost of the next period, as in the chapter,
  which explains the difference from the paper.
