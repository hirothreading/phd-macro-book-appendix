# Fiscal policy at the effective lower bound

"The Effective Lower Bound", section "Fiscal and unconventional policy at the bound". The code adds
government spending to the three-equation New Keynesian model with a lower bound on the interest rate
and answers two questions. By how much does spending raise output? That depends on which minimum
state variable (MSV) solution the economy is in. And can a rule for spending leave exactly one
solution?

## Model

Spending $g_t=(G_t-G)/Y$ is the deviation from its steady state as a share of steady-state output. It
is paid for with lump-sum taxes and does not affect the marginal utility of consumption or of leisure.
With $Y_t=C_t+G_t$,

$$x_t = \mathrm{E}_t x_{t+1} - \sigma^{-1}(i_t - \mathrm{E}_t\pi_{t+1} - r_t^e), \quad
\pi_t = \beta\mathrm{E}_t\pi_{t+1} + \kappa x_t, \quad i_t = \max\{0, \rho+\phi_\pi\pi_t+\phi_y x_t\},$$

$$\hat{y}_t = x_t + \psi_{yg}g_t, \quad r_t^e = r_t^0 - \sigma(1-\psi_{yg})(\mathrm{E}_t g_{t+1}-g_t), \quad
\psi_{yg} = \frac{\sigma}{\sigma+(\varphi+\alpha)/(1-\alpha)}.$$

$r_t^0$ is the efficient real rate when spending is not expected to change, and $\psi_{yg}$ is the
response of efficient output to spending. If spending is a share $s_g$ of output in the steady state,
the coefficient of relative risk aversion is $(1-s_g)\sigma$ and not $\sigma$; the default is $s_g=0$.

The real rate $r_t^0$ and spending follow a Markov chain with a low and a normal state. The low state
continues with probability $p$.

## Method

- `spending_solutions` finds every MSV solution, with [`../elb_coherency/`](../elb_coherency/README.md),
  which `model.jl` includes.
- `output_response` differentiates the solution for given regimes, for any transition matrix.
- `multiplier_at_bound` and `multiplier_away_from_bound` are the closed forms for an absorbing normal
  state. With $\theta=\sigma(1-p)(1-\beta p)/(p\kappa)$ and $\phi_y=0$,

$$\text{at the bound: } \frac{dY_L}{dG_L} = 1+\frac{1-\psi_{yg}}{\theta-1}, \qquad
\text{away from it: } \frac{dY_L}{dG_L} = \psi_{yg}+(1-\psi_{yg})\frac{p\theta}{\phi_\pi-p+p\theta}.$$

- `threshold_spending` is the spending at which the rule asks for a rate of exactly zero.
- `efficient_real_rate` and `output` hold for any path of spending, not only for the two-state one.

The tests compare the closed forms with a solution of the Euler equation, the resource constraint,
marginal cost and price setting, at $\sigma$ from 0.5 to 2.5, and with the formulas of Eggertsson (2011,
Federal Reserve Bank of New York Staff Report 402), Woodford (2011, working paper of June 2010) and
Bilbiie (2022, *American Economic Journal: Macroeconomics* 14(4)).

## A rule for spending

`fiscal_rule.jl` lets spending follow $g_{t+1}-g_t=\psi_\pi\pi_t$ (`GrowthRule`) or
$g_t=\psi_\pi\pi_t$ (`LevelRule`). Under the growth rule

$$r_t^e = r_t^0-\phi_g\pi_t, \qquad \phi_g=\sigma(1-\psi_{yg})\psi_\pi.$$

With two states, an active interest rate rule and $\psi_\pi\geq0$ there is exactly one MSV solution for
every pair of real rates if and only if $\phi_g>1$, whatever the transition probabilities. That is the
condition of Murakami, Shchapov and Zhang (2026, *Journal of Economic Dynamics and Control* 188). With
more than two states it is not always enough. Under the level rule both steady states remain, so there
is never exactly one solution for every real rate.

- `msv_solutions`, `regime_determinants` and `same_sign` from
  [`../elb_coherency/`](../elb_coherency/README.md) apply to `SpendingRuleModel`.
- `low_state_inflation`, `normal_state_inflation` and `lowest_real_rate` are the closed forms of the
  growth rule for an absorbing normal state, and `required_response` gives the $\psi_\pi$ at which
  $\phi_g$ has a given value.
- `spending_path` adds up past inflation: under the growth rule the level of spending has a unit root.

The tests compare the solutions with a search over all regimes in a system written in consumption,
output, marginal cost and spending.

## Parameters

| | $\beta$ | $\sigma$ | $\kappa$ | $\varphi$ | $\alpha$ | $\phi_\pi$ | $\phi_y$ | $\psi_{yg}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Baseline | 0.99 | 1 | 0.172 | 5 | 0.25 | 1.5 | 0 | 0.125 |
| Flatter | 0.99 | 2 | 0.02 | 5 | 0.25 | 1.5 | 0 | 0.222 |

In the baseline $\kappa$ is implied by the structural parameters and is 0.1717 before rounding. The
numbers below use the unrounded value.

## Output

| Figure | Content |
| --- | --- |
| `elb_fiscal_multiplier_persistence` | The multiplier against $p$ in the trap driven by fundamentals, in the one driven by confidence, and away from the bound, at both calibrations |
| `elb_fiscal_rule_region` | The number of MSV solutions against $p$ and $\psi_\pi$, at both calibrations |

| Calibration | $p$ | $\theta$ | At the bound | Away from the bound |
| --- | --- | --- | --- | --- |
| Baseline | 0.5 | 2.94 | 1.45 | 0.65 |
| | 0.8 | 0.30 | -0.26 | 0.35 |
| | 0.9 | 0.07 | 0.06 | 0.21 |
| Flatter | 0.8 | 5.20 | 1.19 | 0.89 |
| | 0.9 | 1.21 | 4.68 | 0.72 |
| | 0.95 | 0.31 | -0.13 | 0.50 |

$\theta=1$ at $p=0.665$ and at $p=0.909$. For $\theta>1$ the trap is driven by fundamentals and the
multiplier is above one; for $\theta<1$ it is driven by confidence and the multiplier is below $\psi_{yg}$.

The spending rule leaves exactly one solution for $\psi_\pi>1.14$ in the baseline and for $\psi_\pi>0.64$
in the flatter calibration.

```bash
julia --project=. build.jl elb_fiscal_multiplier_persistence
julia --project=. build.jl elb_fiscal_rule_region
```
