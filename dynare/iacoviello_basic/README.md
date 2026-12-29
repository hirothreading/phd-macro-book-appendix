# The basic model of Iacoviello (2005)

"Financial Frictions", section "Collateral constraints and monetary policy (Iacoviello, 2005)", basic model. The
`.mod` file has the 17 nonlinear equilibrium conditions of the chapter in levels, in the same
order, and the steady state of "Solving the non-linear model", where output is 1. Dynare
linearises the equations. The solution in Julia is in
[`../../models/iacoviello_basic/`](../../models/iacoviello_basic/README.md), with the parameter
values, and draws the figures. It solves the chapter's reduced log-linear system, so the
nonlinear equations here check the linearisation and the reduction. The two agree to 11 digits. The extended model is in [`../iacoviello_full/`](../iacoviello_full/README.md).

A 1 in a name stands for the prime of the chapter's symbol: `c` is the consumption of
entrepreneurs and `c1` ($c'$) that of patient households. The elasticity of substitution
between goods follows from the markup, $\epsilon = \bar{X}/(\bar{X}-1) = 21$. The stock of
housing, $H = 1$, is a normalisation and has no effect on the responses.

## Run

`run_iacoviello_basic` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).
Dynare warns that `A` has no value. The block `steady_state_model` computes it.

`results/monetary_irfs.csv` has the responses to a monetary policy shock of 0.29 percentage points
at a quarterly rate in quarter 0. The columns are `period` (0 to 40) and the variables, in
percent deviations from steady state. For `R` and `pi`, which are gross quarterly rates, these are
percentage points per quarter.

| Column | |
| --- | --- |
| `c`, `c1` | Consumption of entrepreneurs and patient households |
| `h`, `h1` | Housing of entrepreneurs and patient households |
| `L`, `w` | Labour and the real wage |
| `b` | Real debt of entrepreneurs |
| `Y`, `X` | Output and the markup |
| `q` | House price |
| `R`, `pi` | Nominal interest rate and inflation |
| `pi_star`, `z_1`, `z_2` | Relative reset price and its two auxiliary variables |
| `lambda` | Multiplier on the borrowing constraint |
| `Y_cumulative` | Sum of the responses of output up to the quarter |

Price dispersion is left out, because it does not move to first order.
