# Optimal monetary policy after a cost-push shock

"Optimal Monetary Policy in the New Keynesian Model", section "Optimal policy for an efficient steady state: Discretion vs commitment". The central
bank minimises $\frac{1}{2}\mathrm{E}_t\sum_s\beta^s(\pi_{t+s}^2 + \vartheta x_{t+s}^2)$ subject to

$$\pi_t = \beta \mathrm{E}_t\pi_{t+1} + \kappa x_t + u_t, \quad u_t = \rho_u u_{t-1} + \epsilon_{u,t},$$

where $x_t$ is the gap between output and its efficient level. The same problem in Dynare is in
[`../../dynare/nk_optimal_policy/`](../../dynare/nk_optimal_policy/README.md).

**Discretion.** The central bank takes expected inflation as given in every period:

$$\pi_t = \frac{\vartheta}{\kappa^2+\vartheta(1-\beta\rho_u)}u_t, \quad x_t = -\frac{\kappa}{\vartheta}\pi_t.$$

**Commitment.** It chooses the whole plan in period 0. With $\check p_t = p_t - p_{-1}$,

$$\check p_t = \delta\check p_{t-1} + \frac{\delta}{1-\delta\beta\rho_u}u_t, \quad
x_t = -\frac{\kappa}{\vartheta}\check p_t, \quad
\delta = \frac{1-\sqrt{1-4\beta\gamma^2}}{2\gamma\beta}, \quad
\gamma = \frac{\vartheta}{\vartheta(1+\beta)+\kappa^2}.$$

## Parameters

The values of Galí (2015): $\beta = 0.99$, $\sigma = 1$, $\varphi = 5$, $\alpha = 0.25$,
$\epsilon = 9$ and $\phi = 0.75$. They give $\kappa = 0.172$ and $\vartheta = \kappa/\epsilon = 0.019$.
A period is a quarter.

## Output

Responses to a shock of one percent in period 0, in percent. Inflation is per quarter.

| Figure | $\rho_u$ | | Output gap, period 0 | Inflation, period 0 |
| --- | --- | --- | --- | --- |
| `nk_cost_push_transitory` | 0 | Discretion | -3.54 | 0.39 |
| | | Commitment | -2.79 | 0.31 |
| `nk_cost_push_persistent` | 0.8 | Discretion | -5.13 | 0.57 |
| | | Commitment | -3.69 | 0.41 |

The two figures draw the same plot, which is in `plot_responses.jl`.

## Difference from the published figures

The figures follow two in Galí (2015). In the copies that we compared them with, the output gap
under discretion starts at -9 for both values of $\rho_u$, which is $-\frac{\kappa}{\vartheta}u_0$.
The optimality condition gives $-\frac{\kappa}{\vartheta}\pi_0$, which is plotted here. The other
responses agree. We have not checked which edition the copies come from.
