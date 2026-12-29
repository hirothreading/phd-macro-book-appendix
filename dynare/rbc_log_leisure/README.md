# RBC model with log utility in consumption and leisure

"The Real Business Cycle Model", section "Assessing the RBC model": the model behind the panel "RBC Model Moments"
in the table of model and data moments.

## Equations

The household maximises E Σ βᵗ [ln Cₜ + θ ln(1 - Nₜ)]. The `.mod` file has the nonlinear
conditions, written in logs, and Dynare linearises them:

| Equation | |
| --- | --- |
| Euler equation, capital | 1/C = β E [(1/C(+1)) (α Y(+1)/K + 1 - δ)] |
| Euler equation, riskless bond | 1/C = β RF E [1/C(+1)] |
| Labour supply | θ/(1 - N) = W/C |
| Capital | K = I + (1 - δ) K(-1) |
| Production | Y = A K(-1)^α N^(1-α) |
| Resource constraint | Y = C + I |
| Labour demand | W = (1 - α) Y/N |
| Labour productivity | PROD = Y/N |
| Technology | ln A = ρ ln A(-1) + ε |

RF is the gross real interest rate on a one-period riskless bond, from period t to t+1. The
wage is a constant multiple of labour productivity, so the two have the same moments.

## Calibration

From Eric Sims, "Stylized Business Cycle Facts and the Quantitative Performance of the RBC
Model", lecture notes for Graduate Macro Theory II, University of Notre Dame, Spring 2017.

| α | β | δ | ρ | Standard deviation of ε | Steady-state hours |
| --- | --- | --- | --- | --- | --- |
| 0.33 | 0.99 | 0.02 | 0.974 | 0.009 | 0.33 |

θ is set so that steady-state hours are 0.33, which gives θ = 1.74.

## Run

`run_rbc_log_leisure` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).
It writes `results/moments.csv`, and `rbc_model_moments.jl` turns that into a LaTeX table.

The moments are the theoretical moments of the variables in logs after HP filtering with
λ = 1600. Nothing is simulated, so they do not depend on a random seed or a sample length.

| Column of `moments.csv` | |
| --- | --- |
| `sd`, `relative_sd` | Standard deviation, and its ratio to that of output |
| `corr_output` | Correlation with output in the same quarter |
| `autocorrelation` | First-order autocorrelation |
| `corr_output_lag4`, `corr_output_lead4` | Correlation of the variable at t with output at t-4 and at t+4 |

## Differences from the source

Sims's notes do not say whether the published moments are theoretical or simulated. Of the
entries, all but three are within 0.06 of ours. The notes print -0.23 for the correlation of
hours with output at t+4, and -0.50 and 0.74 for the correlations of productivity and the wage
with output at t-4. The model gives 0.21, 0.22 and 0.22. The last two have to be equal.
