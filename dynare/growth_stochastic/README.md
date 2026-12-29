# Stochastic growth model

"Solving DSGE Models", section "Example: Stochastic growth model". The `.mod` file has the three
nonlinear equations of the chapter in levels, and Dynare linearises them. The solution in Julia is
in [`../../models/growth_stochastic/`](../../models/growth_stochastic/README.md), with the
parameter values, and draws the figure. The chapter linearises
the equations by hand; here Dynare does it, which checks that step. The two agree to 13 digits.

## Equations

| Equation | |
| --- | --- |
| Euler equation | $C_t^{-\sigma} = \beta \mathrm{E}_t C_{t+1}^{-\sigma}(\alpha A_{t+1}K_{t+1}^{\alpha-1} + 1 - \delta)$ |
| Resource constraint | $K_{t+1} = A_t K_t^{\alpha} - C_t + (1-\delta)K_t$ |
| Technology | $\ln A_t = \rho\ln A_{t-1} + \epsilon_t$ |

$K_t$ is the stock at the start of period $t$, which `predetermined_variables` tells Dynare.

## Run

`run_growth_stochastic` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).

`results/irfs.csv` has the responses to a one percent technology shock in period 0. The columns
are `period` (0 to 20), and `C`, `K` and `A` in percent deviations from steady state. Capital is
the stock at the start of the period, so it does not move on impact.
