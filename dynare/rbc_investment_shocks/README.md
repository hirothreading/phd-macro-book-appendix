# RBC model with investment-specific technology shocks

"Real Dynamics in the RBC Model", section "Investment-specific productivity shocks".

## Equations

The planner maximises

$$\mathrm{E}_t\sum_{s=0}^{\infty}\beta^s\left[\log c_{t+s} - \eta\frac{l_{t+s}^{1+\varphi}}{1+\varphi}\right].$$

| Equation | |
| --- | --- |
| Labour market | $\eta l_t^{\varphi} = \frac{1}{c_t}(1-\alpha)y_t/l_t$ |
| Euler equation | $\frac{1}{\zeta_t c_t} = \beta\mathrm{E}_t\frac{1}{c_{t+1}}\left[\alpha\frac{y_{t+1}}{k_{t+1}} + \frac{1-\delta}{\zeta_{t+1}}\right]$ |
| Production | $y_t = A_t k_t^{\alpha}l_t^{1-\alpha}$ |
| Resource constraint | $y_t = c_t + i_t$ |
| Capital | $k_{t+1} = (1-\delta)k_t + \zeta_t i_t$ |
| Neutral technology | $\log A_{t+1} = \rho\log A_t + \epsilon_{A,t+1}$ |
| Investment-specific technology | $\log\zeta_{t+1} = \tau\log\zeta_t + \epsilon_{\zeta,t+1}$ |

A unit of capital costs $1/\zeta_t$ units of output. This price has to be in the Euler equation:
a positive shock makes capital cheap today relative to the future, so it pays to invest now.

## Calibration

The model is quarterly.

| Parameter | Value | Source |
| --- | --- | --- |
| $\beta$ | 0.99 | Standard |
| $\alpha$ | 0.36 | Standard; Christiano, Eichenbaum and Evans (2005) |
| $\delta$ | 0.025 | Standard; Christiano, Eichenbaum and Evans (2005) |
| $\varphi$ | 1 | Unit Frisch elasticity |
| $\rho$ | 0.95 | Smets and Wouters (2007), table 1B |
| $\tau$ | 0.71 | Smets and Wouters (2007), table 1B |
| $\bar{l}$ | 1/3 | Sets $\eta$; no effect on the responses |

## Run

`run_rbc_investment_shocks` in MATLAB, with Dynare on the path (see
[`../README.md`](../README.md)).

| File in `results/` | Content |
| --- | --- |
| `irfs_neutral.csv` | Responses to a one percent shock to $A$ |
| `irfs_investment_specific.csv` | Responses to a one percent shock to $\zeta$ |

The responses cover 40 quarters from the shock in period 0, in percent deviations from steady
state. Capital is the stock at the start of the period, so it does not move on impact.

| Script | Shows |
| --- | --- |
| `rbc_neutral_technology_irfs.jl` | Responses to the neutral shock |
| `rbc_investment_specific_irfs.jl` | Responses to the investment-specific shock |

After an investment-specific shock investment rises by 4.04 percent on impact, hours by 0.63
percent and output by 0.40 percent. Consumption falls by 0.85 percent, and is above its steady
state from period 5.
