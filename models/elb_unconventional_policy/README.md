# Unconventional monetary policy at the effective lower bound

"The Effective Lower Bound", section "Fiscal and unconventional policy at the bound". The New Keynesian
model of [`../elb_coherency/`](../elb_coherency/README.md) in which the central bank can still do
something when its interest rate is at zero. Demand depends on a weighted average of the policy rate
$i_t$ and the notional rate $i^n_t$, the rate that the rule would set without the bound:

$$x_t = \mathrm{E}_t x_{t+1} - \sigma^{-1}(i^u_t - \mathrm{E}_t\pi_{t+1} - r_t), \quad
\pi_t = \beta\mathrm{E}_t\pi_{t+1} + \kappa x_t,$$

$$i^u_t = (1-\alpha_u)i_t + \alpha_u i^n_t, \quad i_t = \max\{0, i^n_t\}, \quad i^n_t = \rho + \phi_\pi\pi_t + \phi_y x_t.$$

The weight $\alpha_u$ measures the strength of unconventional policy. With $\alpha_u=0$ there is none, and
with $\alpha_u=1$ the bound does not matter. The formulation follows Ascari and Mavroeidis (2022) and
Ikeda, Li, Mavroeidis and Zanetti (2024).

## Method

The natural real rate $r_t$ follows a two-state Markov chain (probabilities $p$ and $q$ of staying in the
low and in the normal state). When the bound binds, the response of demand to the rule is $\alpha_u$ times
what it is otherwise, and everything else is as in `../elb_coherency/`: one linear system for each
combination of regimes.

- `msv_solutions` finds all minimum state variable (MSV) solutions, for any number of states.
- `same_sign` (from `../elb_coherency/`) tests whether there is exactly one for every value of the real rate.
- `unique_for_every_real_rate` is the same condition in closed form for two states and $\phi_y=0$. Under
  an active rule, $\phi_\pi>1$, it is $\alpha_u\phi_\pi>1$, for all $p$ and $q$.
- `trap_inflation` and `bound_steady_state_inflation` are closed forms for an absorbing normal state, $q=1$.

## Parameters

$\beta=0.99$, $\sigma=1$, $\kappa=0.172$, $\phi_\pi=1.5$ and $\phi_y=0$, as in `../elb_coherency/`. A period is a quarter.

## Output

| Figure | Content |
| --- | --- |
| `elb_shadow_rate_region` | Where there is exactly one MSV solution for every real rate, for $\alpha_u$ from 0 to 1 and $\phi_\pi$ up to 4, with $p=0.5$ and $p=0.8$, $q=1$ |

The dot in the figure is $\phi_\pi=1.5$, where the threshold is $\alpha_u=2/3$. The solution at the bound that returns to zero
inflation, for a real rate of -4 percent a year in the low state (percent a year; the output gap in percent):

| $p$ | $\alpha_u$ | Inflation | Output gap | Notional rate | Number of MSV solutions |
| --- | --- | --- | --- | --- | --- |
| 0.5 | 0 | -4.1 | -3.0 | -2.2 | 2 |
| | 0.5 | -3.5 | -2.6 | -1.2 | 2 |
| | 0.7 | -3.4 | -2.5 | -1.0 | 1 |
| | 1 | -3.2 | -2.4 | -0.8 | 1 |
| 0.8 | 0 | | | | 0 |
| | 0.5 | -31.2 | -9.5 | -42.9 | 2 |
| | 0.7 | -13.8 | -4.2 | -16.7 | 1 |
| | 1 | -8.5 | -2.6 | -8.7 | 1 |

## How to run

```bash
julia --project=. build.jl elb_shadow_rate_region
```
