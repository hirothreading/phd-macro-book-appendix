# The estimated model of Smets and Wouters (2007)

"The New Keynesian DSGE Model", section "Medium-scale New Keynesian DSGE models: The Smets-Wouters model". A New Keynesian
model with sticky prices and wages, habits, investment adjustment costs, variable capacity
utilisation and seven shocks, estimated by Bayesian methods on seven US series, 1966Q1 to 2004Q4.

F. Smets and R. Wouters (2007), "Shocks and Frictions in US Business Cycles: A Bayesian DSGE
Approach", *American Economic Review* 97(3), 586–606. The formulas and the data appendix are also
in [ECB Working Paper 722](https://www.ecb.europa.eu/pub/pdf/scpwps/ecbwp722.pdf).

## Equations

`smets_wouters_2007.mod` has the linearised equations of the chapter, with the chapter's symbols:
`Phi_p` is Φ_p, `R_dy` is R_Δy, and `mu_ma_p` and `mu_ma_w` are the moving average coefficients
μ_p and μ_w, because `mu_p` and `mu_w` are the mark-ups. `beta_rate` is 100(1/β - 1). The ending
`_f` marks the economy with flexible prices and wages and no mark-up shocks, which defines
potential output.

The chapter writes the coefficients as C₁, I₁ and so on. They are these functions of the
structural parameters, with γ = 1 + γ̄/100, β_γ = βγ^(1-σ_c) and h = λ/γ:

| Equation | Coefficients |
| --- | --- |
| Steady state | R^k = γ^σ_c/β - (1 - δ), I_y = (γ - 1 + δ) α/R^k, C_y = 1 - G_y - I_y, z_y = α |
| Consumption | C₁ = h/(1 + h), C₂ = (σ_c - 1)(1 - α)/(Φ_w C_y)/(σ_c (1 + h)), C₃ = (1 - h)/((1 + h) σ_c) |
| Investment | I₁ = 1/(1 + β_γ), I₂ = 1/((1 + β_γ) γ² φ) |
| Value of capital | Q₁ = (1 - δ)/(R^k + 1 - δ) |
| Installed capital | K₁ = (1 - δ)/γ, K₂ = (1 - K₁)(1 + β_γ) γ² φ |
| Capacity utilisation | z₁ = (1 - ψ)/ψ |
| Prices | π₁ = ι_p/(1 + β_γ ι_p), π₂ = β_γ/(1 + β_γ ι_p), π₃ = (1 - β_γ ξ_p)(1 - ξ_p)/((1 + β_γ ι_p) ξ_p ((Φ_p - 1) ε_p + 1)) |
| Wages | W₁ = 1/(1 + β_γ), W₂ = (1 + β_γ ι_w)/(1 + β_γ), W₃ = ι_w/(1 + β_γ), W₄ = (1 - β_γ ξ_w)(1 - ξ_w)/((1 + β_γ) ξ_w ((Φ_w - 1) ε_w + 1)) |

The formulas are those of the paper. The steady-state ratios follow from two facts. Output net of
fixed costs is paid out to capital services and labour, so that capital services cost αY and
labour (1 - α)Y. And firms pay Φ_w times the wage that households receive.

**The size of the risk premium shock.** In the paper's consumption equation the disturbance ε^b is
multiplied by -C₃, which is about -0.12. Its standard deviation in the paper's Table 1B, 0.24, fits
the paper's figures only if it measures the effect of the shock on consumption, C₃ε^b, with the
sign reversed. The authors' replication code has the shock in this form. With 0.24 as the size of
ε^b, the model gives a response of output of -0.05 percent, where the figure in the paper shows
about 0.43. The `.mod` file therefore has ε^b = ρ_b ε^b(-1) - η^b/C₃: a positive η^b is a fall in
the risk premium.

## Fixed parameters and priors

| δ | G_y | Φ_w | ε_p | ε_w |
| --- | --- | --- | --- | --- |
| 0.025 | 0.18 | 1.5 | 10 | 10 |

δ is the depreciation rate, G_y the share of exogenous spending in output, Φ_w the gross wage
mark-up, and ε_p and ε_w the curvature of the Kimball aggregators for goods and labour.

The 36 priors are those of the paper's Tables 1A and 1B; the block `estimated_params` lists them.
The tables round to two decimals. The file has 0.375 for the standard deviation of σ_c, 0.125 for
the prior means of R_y and R_Δy and 0.625 for that of π̄, as the text of the paper says, and
0.125 for the standard deviation of Φ_p. Where the text and the tables of the paper disagree (the
standard deviation for R_π, 0.125 or 0.25, and the distribution of ρ, normal or beta), the file
follows the tables.

## Data

`us_data.jl` builds the seven series from FRED and writes `data/us_data.csv`. That file is not in
the repository: FRED does not allow stored copies of its data to be passed on. Download the
series with `build.jl --download sw_gdp_growth_decomposition` (see [`../../README.md`](../../README.md)),
then run, from the folder of `build.jl`:

```bash
julia --project=. dynare/smets_wouters_2007/us_data.jl
```

| Column | Series | FRED |
| --- | --- | --- |
| `dlGDP` | Growth of real GDP per head | `GDPC1`, `CNP16OV` |
| `dlCONS` | Growth of consumption per head, deflated with the GDP deflator | `PCEC`, `GDPDEF`, `CNP16OV` |
| `dlINV` | Growth of fixed private investment per head, deflated with the GDP deflator | `FPI`, `GDPDEF`, `CNP16OV` |
| `dlWAG` | Growth of hourly compensation in the non-farm business sector, deflated with the GDP deflator | `COMPNFB`, `GDPDEF` |
| `lHOURS` | Log of average weekly hours in the non-farm business sector times civilian employment, per head, in deviation from its sample mean | `PRS85006023`, `CE16OV`, `CNP16OV` |
| `dlP` | Growth of the GDP deflator | `GDPDEF` |
| `FEDFUNDS` | Federal funds rate, divided by 4 | `FEDFUNDS` |

Growth rates are 100 times log differences. "Per head" means per person aged 16 and over. Monthly
series are averaged over the quarter.

## Estimation

`run_smets_wouters_2007` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)),
after `us_data.jl`. It takes less than ten minutes. It first maximises the posterior density, then
draws two chains of 125,000 draws with the random walk Metropolis-Hastings algorithm and drops the
first fifth of each. The Kalman filter starts from the unconditional distribution of the state in
1966Q1.

| File in `results/` | Content |
| --- | --- |
| `posterior.csv` | Mode, mean, 5th and 95th percentiles, potential scale reduction factor and effective number of draws of each parameter |
| `mh_chains.csv` | Number of draws and acceptance rate of each chain |
| `mode_irfs.csv` | Impulse responses at the mode |
| `posterior_irfs.csv` | Mean and 10th and 90th percentiles of the impulse responses, over 1,200 posterior draws |
| `variance_decomposition.csv` | Forecast error variance shares at the mode |
| `gdp_growth_decomposition.csv` | Contributions of the shocks to quarterly GDP growth at the mode |

Responses are to a shock of one standard deviation in period 0, in percent. Those of inflation and
the interest rate are in percentage points per quarter.

| Script | Shows |
| --- | --- |
| `sw_structural_parameters.jl` | Table: priors and estimates of the structural parameters, in the paper and here |
| `sw_shock_processes.jl` | Table: the same for the shock processes |
| `sw_variance_decomposition.jl` | The variance decomposition of output, inflation and the funds rate |
| `sw_demand_shock_irfs.jl` | The mean responses to the three demand shocks |
| `sw_monetary_policy_irfs.jl` | The responses to a monetary policy shock, with the 10 to 90 percent interval |
| `sw_wage_markup_irfs.jl` | The same for a wage mark-up shock |
| `sw_gdp_growth_decomposition.jl` | The contributions to annual GDP growth, fourth quarter to fourth quarter |

`irf_panels.jl` has what the figures of impulse responses share, and `estimates_table.jl` what the
two tables share. `../../test/test_smets_wouters.jl` solves the model a second time in Julia and
compares the results. `../../test/test_smets_wouters_tables.jl` checks the tables.

## Results and the published version

The estimates are close to the published ones. `published_estimates.csv` has the priors, modes,
means and 5th and 95th percentiles of Tables 1A and 1B of Smets and Wouters (2007), pages 593 and
594, with the two decimals printed there. Table 1B prints the headings "95 percent" and
"5 percent" the wrong way round; in the file, `p05` is the lower number.

| | Paper: mode | Paper: mean | Here: mode | Here: mean | Here: 5 to 95 percent |
| --- | --- | --- | --- | --- | --- |
| Elasticity of the adjustment cost, φ | 5.48 | 5.74 | 5.63 | 5.88 | 4.33 to 7.60 |
| Wage stickiness, ξ_w | 0.73 | 0.70 | 0.73 | 0.70 | 0.60 to 0.80 |
| Price stickiness, ξ_p | 0.65 | 0.66 | 0.69 | 0.69 | 0.60 to 0.77 |
| Price indexation, ι_p | 0.22 | 0.24 | 0.32 | 0.34 | 0.17 to 0.54 |
| Policy response to inflation, R_π | 2.03 | 2.04 | 2.03 | 2.04 | 1.76 to 2.33 |
| Steady-state inflation, π̄ | 0.81 | 0.78 | 0.70 | 0.72 | 0.56 to 0.89 |
| Steady-state hours, l̄ | -0.1 | 0.53 | 1.53 | 1.42 | -0.18 to 3.06 |

The posterior mean of every parameter is inside the paper's 5 to 95 percent interval. The largest
gap between the modes, for l̄, is 1.7 standard deviations; it depends on how the index of hours
is scaled. The chains accept 34 percent of the proposed draws. The potential scale reduction
factors are below 1.01, and the effective number of draws is at least 365. The log marginal data
density is -904.4 (modified harmonic mean).

Differences from the published version:

- The data are those of December 2026. The national accounts have been revised several times since
  the paper, and fixed investment now includes research and development and other intellectual
  property.
- The rental rate of capital depends on capital services and not, as in equation (11) of the paper,
  on installed capital. The chapter's footnote explains why.
- The paper does not say how it starts the Kalman filter, so the start may differ too.
- The paper draws 250,000 times in one sample and drops the first 10,000 draws.
- The responses have the shapes of the paper's Figures 2 and 3. In the paper, the four responses to
  the wage mark-up shock are about 1.2 times as large, and those of inflation to the demand shocks
  are up to a third larger. With the parameters of the paper's tables, this model gives
  nearly the same responses as with ours, so the data do not explain the gap. We do not know what does.
