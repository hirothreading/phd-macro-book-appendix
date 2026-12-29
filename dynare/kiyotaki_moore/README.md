# Credit cycles: the simple model of Kiyotaki and Moore (1997)

"Financial Frictions", section "Credit cycles (Kiyotaki and Moore, 1997)". The `.mod` file has the
eight nonlinear equilibrium conditions of the chapter, with both constraints binding, and the
definition of output. All variables are in levels, and Dynare linearises the equations, which checks
the linearisation by hand in the Julia code. The solution in Julia is in [`../../models/kiyotaki_moore/`](../../models/kiyotaki_moore/README.md), with the
equations and the parameter values, and draws the figure.

A 1 in a name stands for the prime of the chapter's symbol: `k` is the land of farmers and `k1`
($k'$) that of gatherers. Land and debt are chosen in the period, and a shock does not change
the debt that is due.

## Two solutions

The Julia code reduces the linearised model by hand to one state variable, the net worth of
farmers. Dynare keeps their land and their debt as separate states. The two agree to 8 digits.
More cannot be expected: farmers owe almost the whole value of their land, so in Dynare's decision
rule for land the terms in past land and past debt are each thousands of times larger than their
sum, and most digits cancel. The Julia solution agrees with the closed form in the paper to 13
digits.

## Run

`run_kiyotaki_moore` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)).

`results/irfs.csv` has the responses to a productivity shock of 0.0001 percent that lasts for one
period, period 0. The columns are `period` (0 to 12) and the variables, in percent deviations
from steady state:

| Column | |
| --- | --- |
| `x`, `x1` | Consumption of farmers and gatherers |
| `k`, `k1` | Land of farmers and gatherers, chosen in the period |
| `b` | Debt of farmers |
| `q` | Price of land |
| `mu`, `varphi` | Multipliers on the borrowing and the consumption constraint |
| `Y` | Output |

The Julia README explains why the shock is so small. Its size is the parameter `s_e`.
