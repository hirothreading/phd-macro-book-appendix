# Forward guidance

"The Effective Lower Bound", section on forward guidance. How much does an announcement about future
interest rates do today, and what should a central bank promise when the interest rate cannot fall below
zero? The model has two equations, in which households and firms may discount the future more than in the
standard New Keynesian model:

$$x_t = (1-\alpha_1)\mathrm{E}_t x_{t+1} - \sigma^{-1}(i_t - \mathrm{E}_t\pi_{t+1} - r_t), \quad
\pi_t = \beta(1-\alpha_2)\mathrm{E}_t\pi_{t+1} + \kappa x_t.$$

The standard model is $\alpha_1=\alpha_2=0$.

## Method

**An announced cut.** In period 1 the central bank announces that the interest rate will be cut in period
$k$ and will be $\rho=-\ln\beta$ in every other period. The natural real rate is $\rho$ throughout, and both
gaps are zero after period $k$. `announced_cut` solves the model backwards. `response` is the closed form,
which depends on the two roots of the system (`roots`). The effect in period 1 goes to zero as $k$ grows if
and only if the larger root is below one (`effect_dies_out`):

$$\alpha_1[1-\beta(1-\alpha_2)] > \kappa/\sigma.$$

**Optimal policy in three periods.** The natural rate is negative in period 1 and $\rho$ in periods 2 and 3.
The central bank minimises $\frac{1}{2}\sum_t\beta^{t-1}(\pi_t^2+\vartheta x_t^2)$ subject to $i_t\geq0$.

- `commitment` solves the first-order conditions for every combination of periods in which the bound binds
  and keeps the solution with non-negative rates and multipliers. There is exactly one.
- `discretion` closes the gaps in every period in which it can.
- `later_rate_tradeoff` gives the marginal benefit and cost of a lower rate in period 3 when the rate is zero
  in periods 1 and 2, and `later_rate` the rate at which they are equal.

## Parameters

$\beta=0.99$, $\sigma=1$, $\kappa=0.172$ and $\vartheta=0.019$, from
[`../nk_optimal_policy/`](../nk_optimal_policy/README.md). A period is a quarter. The announced cut is one
percentage point a year for one quarter. In the model of three periods the natural rate in period 1 is
$-4$ percent a quarter. The fall has to be large for the later rate to matter: without discounting the
optimal rate in period 3 is below $\rho$ only if the natural rate in period 1 is below $-2.6$ percent a quarter,
and the bound binds in period 2 only if it is below $-1.8$ percent.

## Output

| Figure | Content |
| --- | --- |
| `forward_guidance_puzzle` | An announced cut: the paths for $k=10$, and the effect in period 1 for $k$ up to 20, for three degrees of discounting |
| `forward_guidance_three_period` | Optimal policy in three periods without and with discounting, and the trade-off in the choice of the later rate |
| `forward_guidance_discounting_table` | Table: the discounting in three published calibrations and the larger root at two slopes of the Phillips curve |

A cut in period 10 raises the output gap in period 1 by

| $\alpha_1$, $\alpha_2$ | Larger root | Output gap, percent | Inflation, percent per year |
| --- | --- | --- | --- |
| 0, 0 | 1.503 | 5.95 | 11.96 |
| 0.15, 0.20 | 1.293 | 1.64 | 2.90 |
| 0.5, 0.5 | 0.888 | 0.055 | 0.086 |

The tests compare the closed forms with the recursion and with the equations of all periods solved at once,
and the optimal policy with a direct minimisation of the loss, for several values of $\sigma$. They also
reproduce the interest rates in Figures 1 and B.1 of Nakata, Ogaki, Schmidt and Yoo (2019, "Attenuating the
forward guidance puzzle: Implications for optimal monetary policy", working paper version).

## Run

```bash
julia --project=. build.jl forward_guidance_puzzle
julia --project=. build.jl forward_guidance_three_period
julia --project=. build.jl forward_guidance_discounting_table
julia --project=. test/test_forward_guidance.jl
```

## Discounting and the time at zero

`elb_discounting_duration` asks what discounting does to optimal policy in a crisis of unknown length. It uses the
solver of [`../elb_two_state/`](../elb_two_state/README.md) and its parameters ($\beta=0.99$, $\sigma=2$, $\kappa=0.02$,
$\vartheta=0.0022$, $p=0.9$): the efficient real rate is $-2$ percent a year and recovers with probability 0.1 in each
quarter. The figure counts the expected number of quarters at zero after the recovery, under commitment. Under
discretion it is zero.

Under discretion the solution that returns to the target exists if and only if

$$\theta=\frac{\sigma[1-(1-\alpha_1)p][1-\beta(1-\alpha_2)p]}{p\kappa}>1,$$

which is the same as $p\lambda_1<1$, with $\lambda_1$ the larger root of the announcement's system above. Discounting raises
$\theta$, so the solution exists at every point of the figure.

| $\alpha_1=\alpha_2$ | Same shock: quarters at zero | Same recession: quarters at zero | Real rate it needs | That shock without discounting |
| --- | --- | --- | --- | --- |
| 0 | 3.5 | 3.5 | -2.0 | 3.5 |
| 0.05 | 3.5 | 12.8 | -9.9 | 12.6 |
| 0.1 | 3.4 | 18.4 | -16.6 | 16.9 |
| 0.2 | 2.9 | 15.6 | -28.5 | 22.1 |
| 0.5 | 0.8 | | | |

"Same recession" means that the shock is made larger until the output gap under discretion is -14.3 percent again. This
is the experiment of Nakata, Ogaki, Schmidt and Yoo (2019), except that they also keep inflation the same, with a shock
to the Phillips curve. The rate then stays at zero for longer, but mostly because the shock is larger. The tests repeat
most results of their infinite-horizon model to within about one quarter.

```bash
julia --project=. build.jl elb_discounting_duration
```
