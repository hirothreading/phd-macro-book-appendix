# Optimal policy with a two-state real rate and a lower bound

"The Effective Lower Bound", section "Optimal policy with an infinite horizon". The efficient real rate
$r_t$ is $r_L$ in the low state and $\rho=-\ln\beta$ in the normal state. The low state continues with
probability $p$ and the normal state with probability $q$. The model is

$$x_t = (1-\alpha_1)\mathrm{E}_t x_{t+1} - \sigma^{-1}(i_t - \mathrm{E}_t\pi_{t+1} - r_t), \quad
\pi_t = \beta(1-\alpha_2)\mathrm{E}_t\pi_{t+1} + \kappa x_t, \quad i_t \geq 0,$$

with $\alpha_1=\alpha_2=0$ unless stated. The central bank minimises
$\tfrac12\mathrm{E}\sum_s\beta^s(\pi_{t+s}^2+\vartheta x_{t+s}^2)$.

## Discretion

The central bank takes expectations as given. With $\zeta=-(\vartheta x+\kappa\pi)$ the multiplier on the
bound, its conditions in each state are $\zeta\geq0$, $i\geq0$ and $\zeta i=0$. As in
[`../elb_coherency/`](../elb_coherency/README.md), a state is in PIR (the bound is slack) or ZIR (the
interest rate is zero), and (ZIR, PIR) names the regime in the low state first.

- `discretion_solutions` solves the linear system of each of the four combinations and keeps those that
  satisfy the conditions; `discretion` returns one of them, by default (ZIR, PIR).
- `realised_path` gives the path of a solution when the low state lasts for a given number of periods.
- `existence_ratio` and `lowest_real_rate` are closed forms for existence without discounting. The first
  returns the number $\Psi$, which must be positive for a solution with $r_L<0$ to exist. With
  $r_L<0$ only (ZIR, PIR) and (ZIR, ZIR) can be solutions, and they exist for the same parameters.
  The condition corresponds to Proposition 1 of Nakata and Schmidt (2019; read in the working paper,
  FEDS 2014-105).

## Commitment

`commitment.jl` is for an absorbing normal state, $q=1$. With $\xi$ the multiplier on the Phillips curve and
$\zeta$ that on the bound, the conditions after every history are

$$\pi_t = \xi_t-(1-\alpha_2)\xi_{t-1}+\frac{\zeta_{t-1}}{\beta\sigma}, \quad
\vartheta x_t = -\kappa\xi_t-\zeta_t+\frac{1-\alpha_1}{\beta}\zeta_{t-1}, \quad \zeta_t\geq0,\ i_t\geq0,\ \zeta_t i_t=0,$$

starting from $\xi_{-1}=\zeta_{-1}=0$. The method follows the appendix of Eggertsson and Woodford (2003):

1. Choose a final date by which the crisis has ended with certainty.
2. After the recovery nothing is uncertain any more. [`../elb_perfect_foresight/`](../elb_perfect_foresight/README.md)
   solves this part. For given binding periods, $x$ and $\pi$ in the period of the recovery are affine in the multipliers of
   the period before.
3. During the crisis the time since its start describes the history. Going backwards from the final date, the
   variables of each period are affine in the multipliers of the period before. Forwards from
   $\xi_{-1}=\zeta_{-1}=0$, this gives the path of the multipliers.
4. For each date of recovery, solve step 2 with these multipliers and note in which periods the bound binds. Repeat
   steps 2 to 4 until these periods no longer change.

The loss is strictly convex and the constraints are linear, so a result that satisfies the conditions after every
history is, among plans whose multipliers do not explode, the optimum and the only one. That the repetition settles is not proved. The function stops with an
error if it does not, which did not happen in 1,500 random models.

| Function | Result |
| --- | --- |
| `commitment_plan(m; final_date, continuation, cost_push)` | The solution. `plan.low` has `x`, `π`, `i`, `ξ`, `ζ` while the crisis lasts, and `plan.recovery[n]` the path from the recovery on after a crisis of `n` periods. `continuation` replaces the constant probability `m.p` by a vector: `[1, 1, 0]` is a crisis that is known to last for three periods. `cost_push` (default 0) is added to the right-hand side of the Phillips curve while the crisis lasts |
| `extra_periods(plan)` | How many periods the interest rate stays at zero after the recovery, for a crisis of 1, 2, 3, ... periods |
| `realised_path(plan, crisis; periods)` | `(; r, x, π, i, ξ, ζ)` when the crisis lasts for `crisis` periods. The first element is period 0 |
| `expected_loss(plan)` | The expected loss from period 0 on, comparable with `discretion(m).loss[1]` |

A crisis of $n$ periods has the low state in periods $0,\dots,n-1$. The default final date is 400; at the
parameters below, 100 already gives the same first 20 periods to eleven decimal places. All functions take
$\alpha_1$ and $\alpha_2$ from the model:

```julia
include("commitment.jl")                       # includes model.jl
m = TwoStateModel(; α₁ = 0.1, α₂ = 0.1)
plan = commitment_plan(m)
extra_periods(plan)[1:20]
expected_loss(plan) / discretion(m).loss[1]
```

`include` this file at most once in a module, and not together with another `include` of `model.jl`.

## Parameters

$\beta=0.99$, $\sigma=2$, $\kappa=0.02$, $p=0.9$, $q=1$ and $r_L=-0.005$ (-2 percent per year), after
Eggertsson and Woodford (2003, p. 170 and footnote 36; their $\sigma$ is the inverse of ours). The weight is
$\vartheta=\kappa/9$. A period is a quarter.

## Output

| Figure | Content |
| --- | --- |
| `elb_two_state_existence` | Where the two solutions exist under discretion, for all $p$ and $1-q$ and three values of $r_L$ |
| `elb_two_state_discretion_commitment` | Discretion and commitment in a crisis of ten quarters |
| `elb_two_state_paths_by_duration` | Commitment in crises of 1 to 20 quarters |

At the default parameters the solutions are, with rates in percent per year:

| Solution | Output gap, low | Inflation, low | Output gap, normal | Inflation, normal |
| --- | --- | --- | --- | --- |
| (ZIR, PIR) | -14.3 | -10.5 | 0 | 0 |
| (ZIR, ZIR) | -43.7 | -35.7 | -0.5 | -4.0 |

Under commitment, for a crisis of ten quarters:

| | Discretion | Commitment |
| --- | --- | --- |
| Output gap in quarter 0, percent | -14.3 | -0.7 |
| Output gap when the real rate recovers, percent | 0 | 2.0 |
| Inflation when the real rate recovers, percent a year | 0 | 0.3 |
| Quarters at zero after the recovery | 0 | 4 |
| Expected loss in quarter 0, times $10^6$ | 3,386 | 1.12 |

```bash
julia --project=. build.jl elb_two_state_existence
julia --project=. build.jl elb_two_state_discretion_commitment
julia --project=. build.jl elb_two_state_paths_by_duration
```

`test/test_elb_two_state.jl` checks the conditions after every history, compares the solution with a direct
minimisation of the expected loss over all state-contingent interest rates, and reproduces two numbers of
Eggertsson and Woodford (2003) with $\vartheta=0.0025$. They do not print their weight. With the default, $\vartheta=0.0022$,
the loss under commitment is 0.033 percent of that under discretion, against 0.036 in their table.
