# Gradualism at the effective lower bound

"The Effective Lower Bound", section "Overcoming time inconsistency: Delegation and gradualism". A
central bank that acts under discretion cannot promise a low interest rate after a liquidity trap. The
code shows, in a two-period model, how a dislike of interest rate changes can stand in for the promise.
The idea is that of Nakata and Schmidt (2019), "Gradualism and liquidity traps", *Review of Economic
Dynamics* 31, who study it in a stochastic model with an infinite horizon. We read the working paper,
Finance and Economics Discussion Series 2016-092.

## Model

$$x_1 = x_2 - \sigma^{-1}(i_1 - \pi_2 - r_1^e), \quad \pi_1 = \kappa x_1 + \beta\pi_2, \quad
x_2 = -\sigma^{-1}(i_2-\rho), \quad \pi_2 = \kappa x_2, \quad i_1, i_2 \geq 0.$$

Society's loss is $\frac{1}{2}[\pi_1^2+\vartheta x_1^2+\beta(\pi_2^2+\vartheta x_2^2)]$. The central bank takes
$i_{t-1}$ as given and minimises, period by period, the discounted sum of

$$\frac{1}{2}[(1-\vartheta_{\Delta i})(\pi_t^2+\vartheta x_t^2)+\vartheta_{\Delta i}(i_t-i_{t-1})^2].$$

## Method

Everything is in closed form. In period 2 the bank carries a share $\nu$ of the rate gap over from period 1,

$$i_2-\rho = \nu(i_1-\rho), \quad
\nu = \frac{\vartheta_{\Delta i}}{\vartheta_{\Delta i}+(1-\vartheta_{\Delta i})(\vartheta+\kappa^2)/\sigma^2},$$

and in period 1 its first-order condition is linear in $i_1$, with the bound binding if the solution is negative.

- `gradualism` gives the outcome for a smoothing weight, an initial rate and an efficient real rate.
  A weight of zero is standard discretion.
- `highest_binding_initial_rate` is the initial rate below which the bound binds in period 1.
- `commitment_outcome` is the optimal plan under commitment.
- `loss_minimising_weight` is the weight that society would choose if it knew the shock. It takes the
  largest weight at which the bank still cuts to zero, or the commitment weight if that is smaller. This rule holds at the
  baseline and at plausible parameter values and can fail at extreme ones (for example $\beta=0.1$).

The equations, society's loss and the plan under commitment come from
[`../elb_two_period/`](../elb_two_period/README.md), which `model.jl` includes.

The tests compare the closed forms with backward induction on a grid, at $\sigma$ = 0.5, 1 and 2.

## Parameters

$\beta=0.99$ and $\sigma=1$. The slope $\kappa=0.172$ and the weight $\vartheta=0.019$ come from
[`../nk_optimal_policy/`](../nk_optimal_policy/README.md). In both figures the efficient real rate is
$-1$ percent a quarter in period 1, and the smoothing weight is 0.02, which is the weight that minimises
society's loss when the initial rate is $\rho$ (0.0197), rounded. The paths start from $i_0=\rho$.

## Output

| Figure | Content |
| --- | --- |
| `elb_gradualism_policy_functions` | Period 1 outcomes and society's loss as functions of the initial rate, with and without smoothing |
| `elb_gradualism_paths` | Paths with and without smoothing and under commitment, and society's loss by smoothing weight |

The paths in numbers. The output gap is in percent, inflation and the interest rate in percent a year.

| | $i_1$ | $i_2$ | $x_1$ | $x_2$ | $\pi_1$ | $\pi_2$ | Society's loss |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Without smoothing | 0 | 4.02 | -1.00 | 0 | -0.69 | 0 | 100 |
| With smoothing, weight 0.02 | 0.02 | 2.84 | -0.66 | 0.30 | -0.25 | 0.20 | 34 |
| With smoothing, weight 0.25 | 2.60 | 2.78 | -1.29 | 0.31 | -0.67 | 0.21 | 133 |
| Commitment | 0 | 2.40 | -0.52 | 0.41 | -0.08 | 0.28 | 28 |

```bash
julia --project=. build.jl elb_gradualism_policy_functions
julia --project=. build.jl elb_gradualism_paths
```
