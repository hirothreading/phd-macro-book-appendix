# Baseline real business cycle model

"The Real Business Cycle Model": the log-linear system of the section "Log-linearised system and the steady state",
simulated in "Assessing the RBC model". `rbc_baseline.mod` has the equations, parameter values
and shock of the Dynare listing in that section. It differs in the last command, which has the
option `nograph` and is not followed by `rplot`, and in a few comments.

## Equations

Every variable is a percentage deviation from steady state, and K is capital at the end of
the period. In the order of the `.mod` file:

| Equation | |
| --- | --- |
| Resource constraint | Y = (1 - s) C + s I, with s = I/Y = αδ / (1/β + δ - 1) |
| Production | Y = A + α K(-1) + (1 - α) N |
| Capital | K = δ I + (1 - δ) K(-1) |
| Return on capital | R = [1 - β(1 - δ)] [Y - K(-1)] |
| Euler equation | C = E C(+1) - (1/σ) E R(+1) |
| Labour supply (disutility linear in hours) | N = Y - σ C |
| Technology | A = ρ A(-1) + ε |

## Calibration

The values are those given in the chapter, for a quarterly model.

| α | β | δ | σ | ρ | Standard deviation of ε |
| --- | --- | --- | --- | --- | --- |
| 0.3 | 0.985 | 0.015 | 4 | 0.85 | 0.3 percent |

## Run

`run_rbc_baseline` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).

| File in `results/` | Content |
| --- | --- |
| `irfs.csv` | Responses over 40 quarters to a shock of one standard deviation in period 0 |
| `simulation.csv` | 200 simulated quarters, starting from the steady state |
| `simulation_iid_tfp.csv` | The same random draws when ρ = 0 |

The units are percent, and the interest rate is quarterly. `EPS_A` is the shock in standard
deviations. The simulations use Dynare's default random seed, so they can be repeated.

| Script | Shows |
| --- | --- |
| `rbc_tfp_shock_irfs.jl` | The impulse responses, with the interest rate multiplied by 4 |
| `rbc_simulation_output_consumption_investment.jl` | Output, consumption and investment |
| `rbc_simulation_output_tfp.jl` | Output and TFP |
| `rbc_simulation_output_growth_iid_tfp.jl` | Output growth when ρ = 0 |
