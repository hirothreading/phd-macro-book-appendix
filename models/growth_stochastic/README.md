# Stochastic growth model

"Solving DSGE Models", section "Example: Stochastic growth model". This is the model in `../growth_deterministic/`
with total factor productivity $A_t$. `model.jl` takes the parameters and the steady state
from there.

$$C_t^{-\sigma} = \beta \mathrm{E}_t C_{t+1}^{-\sigma}\left(\alpha A_{t+1}K_{t+1}^{\alpha-1} + 1 - \delta\right),
\quad K_{t+1} = A_t K_t^{\alpha} - C_t + (1-\delta)K_t,
\quad \ln A_{t+1} = \rho \ln A_t + \epsilon_{t+1}$$

## Parameters

$\sigma = 1$, $\beta = 0.95$, $\delta = 0.1$, $\alpha = 0.33$ and $\rho = 0.95$, as in the
chapter.

## Solution

`stochastic_system` is the matrix $B$ of the chapter, for $(\hat{C}_t, \hat{K}_t, \hat{A}_t)$.
`solve_linear_re` gives $\hat{C}_t = 0.5557\hat{K}_t + 0.5728\hat{A}_t$.

A Dynare version of the model, from the nonlinear equations, is in
[`../../dynare/growth_stochastic/`](../../dynare/growth_stochastic/README.md).

## Output

`stochastic_growth_tfp_irfs` plots the responses to a one percent TFP shock in period 0.
Consumption rises by 0.57 percent on impact and by 0.94 percent at its peak, in period 7.
Capital is the stock at the start of the period, so it does not move on impact. Its peak is
1.03 percent, in period 10.
