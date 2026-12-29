# Optimal policy at the lower bound when the path of the real rate is known

"The Effective Lower Bound", section on optimal policy with an infinite horizon. The efficient real
rate $r^e_t$ falls and returns to $\rho=-\ln\beta$, and everybody knows its path from period 0 on
(perfect foresight). The central bank minimises $\frac12\sum_t\beta^t(\pi_t^2+\vartheta x_t^2)$
subject to

$$x_t = (1-\alpha_1)x_{t+1} - \sigma^{-1}(i_t-\pi_{t+1}-r^e_t), \quad
\pi_t = \beta(1-\alpha_2)\pi_{t+1} + \kappa x_t, \quad i_t \geq 0.$$

The experiment is that of Galí (2015, chapter 5): $r^e_t=-1$ percent a quarter for six quarters. With
$\alpha_1=\alpha_2=0$ the model is the standard one; positive values discount the future.

## Method

With the interest rate substituted out, the bound is an upper limit on the output gap,
$x_t \leq (1-\alpha_1)x_{t+1}+\sigma^{-1}(\pi_{t+1}+r^e_t)$. Its multiplier is $\zeta_t\geq0$, and $\xi_t$ is the
multiplier on the Phillips curve. Under commitment

$$\pi_t = \xi_t-(1-\alpha_2)\xi_{t-1}+\frac{\zeta_{t-1}}{\beta\sigma}, \quad
\vartheta x_t = -\kappa\xi_t-\zeta_t+\frac{1-\alpha_1}{\beta}\zeta_{t-1}, \quad \zeta_t i_t=0.$$

The loss is strictly convex and the constraints are linear, so, among paths whose multipliers do not
explode, a path that satisfies these conditions is the optimum, and there is only one.

| Function | Result |
| --- | --- |
| `known_fall(; r_L, t_Z)` | The path of the real rate in the experiment |
| `discretion_path(m, r; periods)` | Discretion: backwards from $x=\pi=0$, the outcome once $r^e=\rho$ for good |
| `commitment_path(m, r; ξ_prev, ζ_prev, periods)` | Commitment for any path `r` followed by $\rho$, given the multipliers of the period before. It finds the periods in which the bound binds |
| `path_given_binding(m, r, binding; ξ_prev, ζ_prev)` | The linear system for given binding periods; an affine function of `ξ_prev` and `ζ_prev` |
| `exit_date_path(m, r, t_C; ...)` | The matrix solution of Galí for a guess that the bound binds from period 0 to $t_C$ |
| `exit_date_check(m, r, t_C)` | The smallest multiplier up to $t_C$ and the interest rate in $t_C+1$, which decide whether the guess passes |
| `price_level(path)` | The log price level relative to the period before the shock: cumulated inflation |
| `price_level_target(m, path)` | The level to which it returns under commitment, for $\alpha_2=0$ and a plan that starts now |
| `loss(m, path)` | The loss over the infinite horizon |

`r` lists the real rate from period 0 on; it is $\rho$ after the end of the list, and an empty list (the default
of `commitment_path`) means that it is $\rho$ from the start. The results are named tuples of vectors whose
first element is period 0: `x`, `π`, `i`, `ζ`, `binding`, `r`, and under commitment `ξ`. Rates and inflation
are per quarter and not in percent. To continue a plan from period $s$, pass the rest of `r` and the
multipliers of period $s-1$.

What the solver assumes and checks:

- The economy returns to the steady state with zero inflation. Paths that stay at the bound for ever are not considered.
- The binding periods may form any pattern. With zero initial multipliers and a constant fall they are an
  initial block. A fall that is announced in advance makes the bound bind before it starts, and with an uneven path of
  $r^e$ or with inherited multipliers there can be several blocks.
- $\zeta_t\geq0$ and $i_t\geq0$ hold in every period. After the last period of the path the multiplier $\xi_t$ shrinks
  at a constant rate, and $i_t\geq0$ in the last period implies the same later. The path is made longer until
  this is the case.

## Parameters

$\beta=0.99$, $\sigma=1$; $\kappa=0.172$ and $\vartheta=0.019$ come from
[`../nk_optimal_policy/`](../nk_optimal_policy/README.md) and do not change with $\sigma$. A period is a quarter.

## Output

| Figure | Content |
| --- | --- |
| `elb_perfect_foresight_gali` | Output gap, inflation and the interest rate under discretion and commitment, the efficient real rate, and the price level relative to the quarter before the shock |
| `elb_exit_date_table` | Table: the check of five guesses for the last period at the bound |

| | Discretion | Commitment |
| --- | --- | --- |
| Output gap in period 0, percent | -13.8 | -2.4 |
| Inflation in period 0, percent a year | -24.1 | -1.3 |
| Price level in period 6, percent | -13.8 | 1.7 |
| Long-run price level, percent | -13.8 | 1.4 |
| Last period with a zero interest rate | 5 | 7 |
| Loss, times 1,000 | 3.13 | 0.056 |

```bash
julia --project=. build.jl elb_perfect_foresight_gali
julia --project=. build.jl elb_exit_date_table
```

`test/test_elb_perfect_foresight.jl` checks the first-order conditions, compares the solver with the matrix
solution and with a direct minimisation of the loss over the path of the interest rate, and confirms that no
other exit date or pattern of binding periods passes.
