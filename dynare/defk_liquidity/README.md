# Liquidity shocks and central bank purchases

"Financial Crises": the model of the section "The Great Escape? (Del Negro, Eggertsson, Ferrero, and
Kiyotaki, 2017)". Entrepreneurs finance investment with government debt, which is liquid, and
with private equity, of which they can sell only a fraction ϕ in each quarter. A liquidity shock
lowers ϕ. Prices and wages are sticky, the nominal interest rate has a zero lower bound, and the
government can buy private equity with government debt.

## Equations

`defk_liquidity.mod` has the 24 equilibrium conditions of the chapter in their nonlinear form, in
the order in which the subsection "Market clearing and equilibrium" lists them, and the process
of ϕ. The tags in the file name them. Two points of notation:

- `K`, `N`, `N_g` and `L` are stocks at the end of the period: `K` is the chapter's K_{t+1}.
- R, Π and Π^w are gross quarterly rates.

| Households and financing | |
| --- | --- |
| Premium of liquidity | Λ = ϰ (q - p^I) / (p^I - θq) |
| Euler equation for bonds | C^(-σ) = β E [C(+1)^(-σ) R/Π(+1) (1 + Λ(+1))] |
| Euler equation for equity | C^(-σ) q = β E {C(+1)^(-σ) [R^k(+1) + (1-δ)q(+1) + Λ(+1)(R^k(+1) + ϕ(+1)(1-δ)q(+1))]} |
| Financing constraint | I = ϰ {[R^k + (1-δ)qϕ] N(-1) + R(-1)L(-1)/Π - τ} / (p^I - θq) |

| Government | |
| --- | --- |
| Taylor rule | R = max{R̄ Π^ψ_π (Y/Ȳ)^ψ_y, 1} |
| Purchases of equity | N^g = ψ_k (ϕ - ϕ̄) |
| Budget constraint | qN^g + R(-1)L(-1)/Π = τ + [R^k + (1-δ)q] N^g(-1) + L |
| Tax rule | τ - τ̄ = ψ_τ [R(-1)L(-1)/Π - R̄L̄ - qN^g(-1)] |

The other conditions are those of a New Keynesian model with capital, investment adjustment costs,
and Calvo prices and wages.

The convenience yield is CY = E[Λ(+1)]. In the steady state it is measured as the spread between a
bond without convenience services and government debt, 1/β - R.

## Calibration

The chapter's table lists these values, for a quarterly model.

| β | γ | δ | ϕ̄ | θ | ϰ | Debt over annual output |
| --- | --- | --- | --- | --- | --- | --- |
| 0.9934 | 0.34 | 0.0242 | 0.309 | 0.792 | 0.00945 | 0.40 |

| σ | υ | ζ_p, ζ_w | ε_p, ε_w | S″(1) | ψ_π | ψ_y | ψ_τ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 1 | 0.75 | 0.1 | 0.75 | 1.5 | 0.125 | 0.1 |

| | ϕ falls by | ρ_ϕ | ψ_k |
| --- | --- | --- | --- |
| Baseline | 0.218 | 0.9534 | -4.801 |
| Crisis lasting 20 quarters | 0.218 | 0.9844 | -4.801 |

**Source.** Table 1 of the paper, which rounds to three decimals. The paper's targets are very
sensitive to the next decimals: its rounded values give a convenience yield of 0.60 percent, not
0.455. The fourth and fifth decimals of β, δ and ϰ are ours. They are chosen to come close to the
targets of the paper's Table 2, and they round to its Table 1. The fourth decimal of ρ_ϕ is also
ours. It makes the lower bound bind for 6 and for
20 quarters, as in the paper.

| Target | Paper | Here |
| --- | --- | --- |
| Convenience yield, annual percent | 0.455 | 0.458 |
| Debt ratio at which it becomes zero | 0.548 | 0.552 |
| Real interest rate, annual percent | 2.20 | 2.20 |
| Liquidity share, percent | 12.55 | 12.54 |
| Labour share | 0.66 | 0.66 |
| Investment over output | 0.264 | 0.264 |

The paper labels the shock a "percent log change". It is a change in the level of ϕ, from 0.309 to
0.091: the text of the paper speaks of a fall of about 70 percent.

ψ_k depends on the unit in which equity is measured, and so on the scale of the economy. The paper
does not state ω, the weight on the disutility of labour, or productivity. With ω = 1 and A = 1,
the purchases are 9.9 percent of annual output, and the paper has "about 10 percent".

## Solution

The shock arrives in quarter 0, nobody expects another one, and the economy returns to its steady
state. Dynare solves the nonlinear equations of all 600 quarters at once with Newton's method
(`perfect_foresight_solver`), so the quarters in which the bound binds are part of the solution. The
authors also solve the model in this way. A log-linear solution would be poor for a shock of this
size.

The steady state has a closed form: the financing constraint gives r^k as a linear function of q,
and the Euler equation for equity is then a quadratic in q.

`../../test/test_defk_liquidity.jl` writes the 24 conditions a second time, in Julia, solves them
with its own Newton iteration, and checks that the paths are the same.

## Run

`run_defk_liquidity` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)). With
MATLAB R2026a on macOS, `matlab -batch` reports a crash when it closes. By then it has written all
the files.

| File in `results/` | Equity purchases | Zero lower bound | Prices and wages |
| --- | --- | --- | --- |
| `baseline.csv` | yes | yes | sticky |
| `no_purchases.csv` | no | yes | sticky |
| `long_crisis.csv` | yes | yes | sticky |
| `long_crisis_no_purchases.csv` | no | yes | sticky |
| `no_bound.csv` | yes | no | sticky |
| `no_bound_no_purchases.csv` | no | no | sticky |
| `flexible_no_purchases.csv` | no | no | flexible |

`steady_state.csv` has the steady state in levels. The responses run over 41 quarters:

| Columns | Unit |
| --- | --- |
| `Y`, `C`, `I`, `H`, `w`, `q` | Percent deviation from steady state (100 times the log difference) |
| `Pi`, `R`, `real_rate` | Net rate, annual percent. Steady-state inflation is zero |
| `convenience_yield` | Difference from steady state, annual basis points |
| `value_of_capital` | Nominal value of the capital at the start of the quarter, PqK, percent deviation |
| `purchases` | Equity held by the government, percent of steady-state annual output |
| `phi` | Resaleability ϕ, level |

| Script | Shows |
| --- | --- |
| `defk_convenience_yield.jl` | The steady-state convenience yield against government debt, from `steady_state.jl` |
| `defk_macro_responses.jl` | Output, consumption, investment, inflation and the interest rate, with US data |
| `defk_financial_responses.jl` | The convenience yield, and the value of capital with US data |
| `defk_policy_effect.jl` | The gains from purchases, in the baseline and in a long crisis |
| `defk_nominal_rigidities.jl` | Sticky against flexible prices and wages |
| `defk_without_elb.jl` | The responses without the zero lower bound |

`crisis_data.jl` constructs the US data, `crisis_panels.jl` and `responses.jl` draw the panels.

## Compared with the paper

Responses in quarter 0. The paper's values for the first two blocks are from Table A-1 of its
online appendix; those with "about" are from its text or read off its figures.

| | Paper | Here |
| --- | --- | --- |
| **Baseline** | | |
| Output, percent | -4.41 | -4.35 |
| Consumption, percent | -1.32 | -1.27 |
| Investment, percent | -14.17 | -14.12 |
| Inflation, annual percentage points | -2.51 | -2.49 |
| Nominal value of capital, percent | -1.80 | -1.75 |
| Convenience yield, basis points | 180 | 176 |
| **Without purchases** | | |
| Output, percent | -5.78 | -5.73 |
| Inflation, annual percentage points | -3.50 | -3.50 |
| **Long crisis without purchases** | | |
| Output, percent | almost -20 | -18.7 |
| Inflation, annual percentage points | about -15 | -16.0 |
| **Flexible prices and wages, without purchases** | | |
| Output, percent | about -1.0 | -0.97 |
| Consumption, percent | about 1.8 | 1.78 |
| Real interest rate, annual percent | about -1.2 | -1.20 |
| **No lower bound, without purchases** | | |
| Output, percent | about -2.9 | -2.97 |
| Nominal interest rate, annual percent | about -3.1 | -3.07 |

Differences:

- Some equations of the paper's online appendix have slips. The model here has the corrected ones,
  which the footnotes of the chapter explain.
- The lower bound is left out of the case with flexible prices. That reproduces the paper's figure.
  With the bound, the price level would fall by half on impact, and this would raise the real value of
  government debt so much that investment would fall by only 3 percent.
- The rise in the convenience yield is four times the quarterly premium. Measured as the spread between
  annualised gross real returns, with compounding, it is 181 basis points, which may explain the
  difference from the paper's 180.
- The US data are current ones, and the paper used those of its time. The value of capital falls by
  up to 16 percent in the current Financial Accounts, and by up to 23 percent in the paper. It leaves
  out the small equity holdings of the federal government under the Troubled Asset Relief Program.
- The paper's series for the convenience yield in the crisis comes from proprietary bond data, so
  the figure shows the model only.
