# RBC model with habits and investment adjustment costs

"Real Dynamics in the RBC Model", sections "Habits" and "Adjustment costs". One `.mod` file covers both extensions of
the real business cycle model: γ switches on external habits and κ switches on investment
adjustment costs. Hours vary, as in "The Real Business Cycle Model".

## Equations

The representative agent maximises

$$\mathrm{E}_t\sum_{s=0}^{\infty}\beta^s\left[\frac{1}{1-\sigma}\left(\frac{c_{t+s}}{v_{t+s}}\right)^{1-\sigma} - \eta\frac{l_{t+s}^{1+\varphi}}{1+\varphi}\right],
\quad v_t = C_{t-1}^{\gamma},$$

and takes aggregate consumption $C_{t-1}$ as given. In equilibrium $c_t = C_t$.

| Equation | |
| --- | --- |
| Marginal utility of consumption | $\lambda_t = c_t^{-\sigma}c_{t-1}^{\gamma(\sigma-1)}$ |
| Labour market | $\eta l_t^{\varphi} = \lambda_t(1-\alpha)y_t/l_t$ |
| Euler equation | $q_t\lambda_t = \beta\mathrm{E}_t\lambda_{t+1}[\alpha y_{t+1}/k_{t+1} + (1-\delta)q_{t+1}]$ |
| First-order condition for investment | $1 = q_t[1 - s(x_t) - s'(x_t)x_t] + \beta\mathrm{E}_t\frac{\lambda_{t+1}}{\lambda_t}q_{t+1}s'(x_{t+1})x_{t+1}^2$, with $x_t = i_t/i_{t-1}$ |
| Production | $y_t = A_t k_t^{\alpha}l_t^{1-\alpha}$ |
| Resource constraint | $y_t = c_t + i_t$ |
| Capital | $k_{t+1} = (1-\delta)k_t + [1 - s(x_t)]i_t$ |
| Technology | $\log A_{t+1} = \rho\log A_t + \epsilon_{A,t+1}$ |

The adjustment cost is $s(x) = \frac{\kappa}{2}(x-1)^2$, which has $s(1) = s'(1) = 0$ and
$s''(1) = \kappa$, as the chapter assumes. Only these three values matter to first order.

## Calibration

The model is quarterly.

| Parameter | Value | Source |
| --- | --- | --- |
| $\beta$ | 0.99 | Standard |
| $\alpha$ | 0.36 | Standard; Christiano, Eichenbaum and Evans (2005) |
| $\delta$ | 0.025 | Standard; Christiano, Eichenbaum and Evans (2005) |
| $\varphi$ | 1 | Unit Frisch elasticity |
| $\rho$ | 0.95 | Smets and Wouters (2007), table 1B |
| $\sigma$ | 4 | The value in "The Real Business Cycle Model". It has to be above 1: with $\sigma = 1$ the habits drop out |
| $\gamma$ | 0 or 0.95 | See below |
| $\kappa$ | 0 or 5.74 | Smets and Wouters (2007), table 1A, posterior mean |
| $\bar{l}$ | 1/3 | Sets $\eta$; no effect on the responses |

Smets and Wouters write the habit as a difference, $c_t - hC_{t-1}$, and estimate $h = 0.71$.
Leaving out growth, their Euler equation gives lagged consumption the weight $h/(1+h) = 0.415$.
The Euler equation of the chapter gives it $\gamma(\sigma-1)/[\gamma(\sigma-1)+\sigma]$, which is
0.416 for $\sigma = 4$ and $\gamma = 0.95$.

## Run

`run_rbc_habits` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).
Dynare warns that `eta` has no value. The block `steady_state_model` computes it.

| File in `results/` | γ | κ |
| --- | --- | --- |
| `irfs_no_habits.csv` | 0 | 0 |
| `irfs_habits.csv` | 0.95 | 0 |
| `irfs_habits_adjustment_costs.csv` | 0.95 | 5.74 |

Each file has the responses over 40 quarters to a one percent technology shock in period 0, in
percent deviations from steady state. Capital is the stock at the start of the period, so it
does not move on impact.

| Script | Shows |
| --- | --- |
| `rbc_habits_tfp_irfs.jl` | The responses with and without habits, without adjustment costs |
| `rbc_adjustment_costs_tfp_irfs.jl` | The responses with and without adjustment costs, with habits |

`irf_comparison.jl` draws both figures.

With habits consumption rises by 0.12 percent on impact, against 0.23 percent without them. Its
peak is higher: 0.60 percent against 0.27 percent. Adding adjustment costs makes investment
hump-shaped: it rises by 0.74 percent on impact and by 1.91 percent at its peak, in period 7,
against 4.53 percent on impact without them. Hours then fall on impact, by 0.70 percent.
