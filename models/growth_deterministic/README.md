# Deterministic growth model

"Solving DSGE Models", section "Example: Deterministic growth model". Capital $K_t$ is the stock at the start of
period $t$.

$$C_t^{-\sigma} = \beta C_{t+1}^{-\sigma}\left(\alpha K_{t+1}^{\alpha-1} + 1 - \delta\right),
\qquad K_{t+1} = K_t^{\alpha} - C_t + (1-\delta)K_t$$

## Parameters

The values are those of the chapter, which follows Eric Sims's notes on solving linearised
rational expectations models (2017).

| Parameter | Value | |
| --- | --- | --- |
| $\sigma$ | 1 | Inverse of the intertemporal elasticity of substitution |
| $\beta$ | 0.95 | Discount factor |
| $\delta$ | 0.1 | Depreciation rate |
| $\alpha$ | 0.33 | Capital share |

The steady state is $\bar{K} = 3.16$ and $\bar{C} = 1.146$.

## Solutions

- **Linear.** `linearised_system` is the matrix $B$ of the chapter, for
  $(\hat{C}_t, \hat{K}_t)$. `solve_linear_re` gives $\hat{C}_t = 0.5557\hat{K}_t$, and
  `linear_policy` puts this in levels.
- **Nonlinear.** `value_function_iteration` solves the Bellman equation on a grid of 201 points
  between 0.1 and 2 times $\bar{K}$, evenly spaced in $\ln K$. A cubic spline gives the value
  function between the points, and golden-section search finds the best $K_{t+1}$.

A Dynare version of the linear solution is in
[`../../dynare/growth_deterministic/`](../../dynare/growth_deterministic/README.md).

## Output

`growth_policy_linear_vs_vfi` plots both policy functions between 0.25 and 1.75 times
$\bar{K}$. They have the same level and slope at the steady state. The linear one is higher
everywhere else: by 0.1 percent at $0.9\bar{K}$, 4.5 percent at $0.5\bar{K}$, 18 percent at
$0.25\bar{K}$ and 2.7 percent at $1.75\bar{K}$.
