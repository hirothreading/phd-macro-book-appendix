# Coherency and completeness at the effective lower bound

"The Effective Lower Bound", section "Coherency and completeness". When the interest rate cannot fall
below zero, a model may have no minimum state variable (MSV) solution, one, or several. The code finds
all of them in two models in which the natural real rate $r$ follows a Markov chain:

| Model | Equations |
| --- | --- |
| Fisherian | $i_t = r_t + \mathrm{E}_t\pi_{t+1}$, $\quad i_t = \max\{0, \rho+\phi_\pi\pi_t\}$ |
| New Keynesian | $x_t = \mathrm{E}_t x_{t+1} - \sigma^{-1}(i_t - \mathrm{E}_t\pi_{t+1} - r_t)$, $\quad \pi_t = \beta\mathrm{E}_t\pi_{t+1} + \kappa x_t$, $\quad i_t = \max\{0, \rho+\phi_\pi\pi_t+\phi_y x_t\}$ |

The low state continues with probability $p$ and the normal state, in which $r=\rho=-\ln\beta$, with
probability $q$.

## Method

In an MSV solution every variable depends only on the current state. Each state is in one of two
regimes, PIR (positive interest rate) or ZIR (zero interest rate); (ZIR, PIR) names the regime in the
low state first. Given the regimes, the model is a linear system with one equation per state,

$$\boldsymbol{S}\boldsymbol{\pi} + \boldsymbol{i} = \boldsymbol{r}, \quad
\boldsymbol{S} = \frac{\sigma}{\kappa}(\boldsymbol{I}-\boldsymbol{P})(\boldsymbol{I}-\beta\boldsymbol{P}) - \boldsymbol{P},$$

where $\boldsymbol{P}$ is the transition matrix; the first term of $\boldsymbol{S}$ is zero in the Fisherian model.

- `msv_solutions` solves the system of every combination of regimes and keeps the solutions that are
  consistent with their regimes. It takes a chain with any number of states $k$; there are $2^k$ combinations.
- `same_sign` is the test of Gourieroux, Laffont and Monfort (1980), as restated by Ascari and
  Mavroeidis (2022): there is exactly one MSV solution for every value of $r$ if and only if the
  determinants of all combinations have the same sign.
- The closed forms (`low_state_inflation`, `lowest_real_rate`, `slope_ratio`) are for an absorbing
  normal state, $q=1$, and $\phi_y=0$.

## Parameters

$\beta=0.99$, $\sigma=1$, $\phi_\pi=1.5$ and $\phi_y=0$. The slope $\kappa=0.172$ comes from
[`../nk_optimal_policy/`](../nk_optimal_policy/README.md). A period is a quarter.

## Output

| Figure | Content |
| --- | --- |
| `elb_fisher_msv_solutions` | Inflation in the low state in each solution of the Fisherian model, $p=0.8$, $q=1$ |
| `elb_demand_supply_kink` | Demand and supply in the low state of the New Keynesian model, $p=0.5$ and $p=0.8$, $q=1$ |
| `elb_coherency_region` | Where the same-sign condition holds, for all $p$, $q$ and $\phi_\pi$ up to 2 |

With $q=1$ and the slope ratio $\theta=\sigma(1-p)(1-\beta p)/(p\kappa)$, the New Keynesian model has these
solutions with (·, PIR), that is, with zero inflation in the normal state. Rates are in percent per year.

| $p$ | $\theta$ | Real rate in the low state | Solutions |
| --- | --- | --- | --- |
| 0.5 | 2.94 | above -2.6 | One, PIR in the low state |
| | | below -2.6 | One, ZIR in the low state |
| 0.8 | 0.30 | above 1.5 | Two, PIR and ZIR in the low state |
| | | below 1.5 | None |

$\theta=1$ at $p=0.665$. With an active rule there are further solutions in which inflation in the
normal state is $-\rho$.

The third figure has $p+q-1$ on its horizontal axis because the condition depends on $p$ and $q$ only
through this sum, the autocorrelation of the real rate. The tests check the closed forms against
the search, and both against the published results of Ascari and Mavroeidis (2022).
