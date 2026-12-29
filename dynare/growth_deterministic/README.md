# Deterministic growth model

"Solving DSGE Models", section "Example: Deterministic growth model". The `.mod` file has the
two nonlinear equations of the chapter in levels, and Dynare linearises them. The solution in Julia
is in [`../../models/growth_deterministic/`](../../models/growth_deterministic/README.md), with
the parameter values. That folder also has the value function iteration, which has no Dynare
version. The chapter linearises the
equations by hand; here Dynare does it, which checks that step. The two linear solutions agree to
14 digits.

## Equations

| Equation | |
| --- | --- |
| Euler equation | $C_t^{-\sigma} = \beta C_{t+1}^{-\sigma}(\alpha K_{t+1}^{\alpha-1} + 1 - \delta)$ |
| Resource constraint | $K_{t+1} = K_t^{\alpha} - C_t + (1-\delta)K_t$ |

$K_t$ is the stock at the start of period $t$.

## Solution

The model has no shock, and Dynare's `stoch_simul` needs one. The `.mod` file therefore uses
Dynare's commands for perfect foresight: capital starts away from the steady state, and
`perfect_foresight_solver(linear_approximation)` finds the path back to it in the linearised
model. This is the saddle path, so its points lie on the linear policy function
$C_t = \bar{C} + 0.5557(\bar{C}/\bar{K})(K_t - \bar{K})$. `check` prints the eigenvalues of the
chapter, 0.85 and 1.24.

Without the option `linear_approximation` Dynare solves the nonlinear model.

## Run

`run_growth_deterministic` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).

| File in `results/` | Capital in period 0 |
| --- | --- |
| `saddle_path_from_below.csv` | $0.25\bar{K}$ |
| `saddle_path_from_above.csv` | $1.75\bar{K}$ |

These are the two ends of the figure `growth_policy_linear_vs_vfi`, which the Julia code draws.
The columns are `period` (0 to 40), and `K` and `C` in levels.
