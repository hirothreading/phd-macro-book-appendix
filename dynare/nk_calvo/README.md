# New Keynesian model with Calvo pricing

"The New Keynesian DSGE Model": the canonical New Keynesian model without capital, solved from its nonlinear
equilibrium conditions to first order. `nk_calvo.mod` holds both monetary policy rules of the
chapter: exogenous money growth (section "Quantitative analysis") and a Taylor rule (section
"The canonical New Keynesian model with a Taylor Rule and Calvo pricing").

## Equations

The names of the variables are those of the chapter. Rates are net, except R = 1 + i.

| Equation | |
| --- | --- |
| Euler equation | C^(-σ) = β E [R / (C(+1)^σ (1 + π(+1)))] |
| Labour supply | ψ N^φ = w / C^σ |
| Money demand | m = θ (R/i) C^σ |
| Real marginal cost | mc = w / A |
| Goods market clearing | C = Y |
| Aggregate production | Y = A N / v^p |
| Price dispersion | v^p = (1 - ϕ)(1 + π#)^(-ϵ) (1 + π)^ϵ + (1 + π)^ϵ ϕ v^p(-1) |
| Evolution of the price level | (1 + π)^(1-ϵ) = (1 - ϕ)(1 + π#)^(1-ϵ) + ϕ |
| Reset price | 1 + π# = ϵ/(ϵ - 1) (x₁/x₂)(1 + π) |
| Auxiliary variables | x₁ = mc Y / C^σ + ϕβ E [(1 + π(+1))^ϵ x₁(+1)] |
| | x₂ = Y / C^σ + ϕβ E [(1 + π(+1))^(ϵ-1) x₂(+1)] |
| Productivity | ln A = ρ_a ln A(-1) + ϵ_a |
| Money growth rule | Δln m = (1 - ρ_m) π̄ - π + ρ_m Δln m(-1) + ρ_m π(-1) + ϵ_m |
| or Taylor rule | i = (1 - ρ_i) ī + ρ_i i(-1) + (1 - ρ_i)[ϕ_π (π - π̄) + ϕ_y (ỹ - steady-state ỹ)] + ϵ_i |

Here φ is the inverse Frisch elasticity (`varphi`) and ϕ the probability that a firm cannot
change its price (`phi`). Three definitions complete the model:

| Definition | |
| --- | --- |
| Real interest rate | 1 + r = R / (1 + π(+1)), its expected value to first order |
| Flexible-price output | Y^f = [(1/ψ)(ϵ - 1)/ϵ]^(1/(σ+φ)) A^((1+φ)/(σ+φ)) |
| Output gap | ỹ = ln Y - ln Y^f |

The steady state is computed from the closed form in the chapter, for any steady-state
inflation rate `pi_bar`.

## Calibration

The values are those given in the chapter, for a quarterly model. Those of the first table
follow Eric Sims's lecture notes (2017).

| β | σ | φ | ψ | θ | ϵ | ϕ | ρ_a | π̄ | Standard deviation of ϵ_a |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.99 | 1 | 1 | 1 | 1 | 10 | 0.75 | 0.95 | 0 | 0.01 |

| Money growth rule | | Taylor rule | | | |
| --- | --- | --- | --- | --- | --- |
| ρ_m | Standard deviation of ϵ_m | ρ_i | ϕ_π | ϕ_y | Standard deviation of ϵ_i |
| 0 | 0.01 | 0.8 | 1.5 | 0 | 0.0025 |

## Run

`run_nk_calvo` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)). It
solves the model twice, once for each rule.

| File in `results/` | Rule | Shock of one standard deviation in period 0 |
| --- | --- | --- |
| `money_rule_productivity_irfs.csv` | Money growth | Productivity |
| `money_rule_monetary_irfs.csv` | Money growth | Money supply |
| `taylor_rule_productivity_irfs.csv` | Taylor | Productivity |
| `taylor_rule_monetary_irfs.csv` | Taylor | Monetary policy |

The responses run over 20 quarters. They are in percent deviations from steady state, and for
i, r and π in percentage points per quarter, not at an annual rate. The price level P and
nominal money M are not stationary, so the model does not contain them. The script computes P
by cumulating inflation, and M = mP.

Each figure has the name of its file with `nk_` in front. `irf_panels.jl` draws the panels
that the four figures share.

`../../test/test_nk_calvo.jl` solves the log-linear system in Julia and checks that it gives the
same responses. It writes the chapter's system for the deviation of the net interest rate i,
which is what the figures show. The log deviation of the gross rate, the chapter's î, is βi.
The chapter's log-linear Taylor rule does not distinguish between the two, which changes no
response under that rule by more than 2 percent of its largest value.

## Differences from the published version

The model and the figures follow Sims (2017). His figures for the Taylor rule match this model
with steady-state inflation of about 0.5 percent per quarter, not zero. Here it is zero
under both rules, so that they are compared at the same steady state. The responses of money
under the Taylor rule are therefore larger than his: after the productivity shock, nominal
money rises by up to 7.9 percent, not 5.4 percent.
