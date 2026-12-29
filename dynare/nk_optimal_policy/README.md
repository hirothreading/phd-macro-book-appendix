# Optimal monetary policy after a cost-push shock

"Optimal Monetary Policy in the New Keynesian Model", section "Optimal policy for an efficient
steady state: Discretion vs commitment". The book's figures come from the closed-form solution in
Julia, in [`../../models/nk_optimal_policy/`](../../models/nk_optimal_policy/README.md). This is
the same problem in Dynare, and the two agree: `../../test/test_dynare_new_keynesian.jl` compares
them.

## Equations

`nk_optimal_policy.mod` has the constraints of the central bank and its loss function:

| | |
| --- | --- |
| New Keynesian Phillips curve | π = β E π(+1) + κ x + u |
| Cost-push shock | u = ρ_u u(-1) + ϵ_u |
| Loss in one period | ½ (π² + ϑ x²), discounted with β |

Here x is the gap between output and its efficient level. The optimality conditions are not in the
file. Dynare derives them:

- **Commitment** (`COMMITMENT=1`) uses `planner_objective`, `ramsey_model` and `stoch_simul`. This
  is exactly the chapter's plan from period 0, in which the multiplier of period -1 is zero.
  Dynare's responses start from the steady state, and the steady-state value of the multiplier is
  also zero. The responses under the timeless perspective are therefore the same here.
- **Discretion** (`COMMITMENT=0`) uses `planner_objective` and `discretionary_policy`, with x as the
  instrument. This is the chapter's problem in every period, with expected inflation given: the
  model has no endogenous state variable through which policy could change later choices. The
  option `discretionary_tol=1e-14` replaces the default 1e-7, because the solution is iterative.

## Calibration

The values are those given in the chapter, for a quarterly model.

| β | σ | φ | α | ϵ | ϕ | ρ_u | Standard deviation of ϵ_u |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.99 | 1 | 5 | 0.25 | 9 | 0.75 | 0 or 0.8 | 1 percent |

They give κ = 0.172 and ϑ = κ/ϵ = 0.019.

## Run

`run_nk_optimal_policy` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)). It
solves four cases. Dynare warns that some parameters are not used in the model: they enter only
through κ, or only in the loss function.

| File in `results/` | Policy | ρ_u |
| --- | --- | --- |
| `discretion_transitory_irfs.csv` | Discretion | 0 |
| `discretion_persistent_irfs.csv` | Discretion | 0.8 |
| `commitment_transitory_irfs.csv` | Commitment | 0 |
| `commitment_persistent_irfs.csv` | Commitment | 0.8 |

The responses are to a shock of one percent in period 0 and run to period 12, in percent.

| Column | |
| --- | --- |
| `period` | Quarters since the shock |
| `x` | Output gap |
| `pi` | Inflation, per quarter |
| `u` | Cost-push shock |
| `p` | Price level relative to the period before the shock: the sum of `pi`, computed in the script |
