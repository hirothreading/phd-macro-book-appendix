# New Keynesian model with a lower bound on the interest rate, solved with OccBin

"The Effective Lower Bound", section on solving models with an occasionally binding constraint. The
three-equation model with an interest rate that cannot fall below zero, after a fall in the efficient
real rate. OccBin, the piecewise-linear method of Guerrieri and Iacoviello (2015), is part of Dynare.

## Equations

| Equation | |
| --- | --- |
| Dynamic IS equation | x = E x(+1) - (i - E π(+1) - r_e)/σ |
| New Keynesian Phillips curve | π = β E π(+1) + κ x |
| Notional rate | i_n = ρ + ϕ_π π + ϕ_y x |
| Interest rate, bound slack (reference regime) | i = i_n |
| Interest rate, bound binding (alternative regime) | i = 0 |
| Efficient real rate | r_e = (1 - ρ_e) ρ + ρ_e r_e(-1) + ϵ_e |

Here x is the gap between output and its efficient level, and ρ = -ln β is the real rate in the steady
state. All variables are in levels. The bound binds when i_n is negative and stops binding when i_n is
positive: `occbin_constraints` in `nk_elb_occbin.mod`.

The fall in r_e is a surprise in the first period. After it everyone expects no further shocks, and
the bound is slack for good from some period on.

## Calibration

A period is a quarter. κ is that of [`../nk_optimal_policy/`](../nk_optimal_policy/README.md).

| β | σ | κ | ϕ_π | ϕ_y | ρ_e | Fall in r_e, percentage points a year |
| --- | --- | --- | --- | --- | --- | --- |
| 0.99 | 1 | 0.172 | 1.5 | 0 | 0.8 | 2 (small) or 6 (large) |

With these values the bound binds after a fall of more than 2.53 percentage points. The small fall
takes r_e from 4.02 to 2.02 percent a year, and the bound is not reached. The large one takes it to
-1.98 percent, and the interest rate is zero for four quarters.

## Run

`run_nk_elb_occbin` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)). It solves
the model for the two falls and writes `results/small_fall.csv` and `results/large_fall.csv`, with one
row per quarter.

| Column | |
| --- | --- |
| `period` | Quarters since the shock |
| `x`, `pi`, `i` | Output gap in percent; inflation and the interest rate in percent a year |
| `i_n`, `r_e` | Notional rate and efficient real rate, percent a year |
| `x_linear`, `pi_linear`, `i_linear` | The same variables without the bound |
| `bound` | 1 if the bound binds in the quarter, from OccBin's regime history |

## Output

| Figure | Content |
| --- | --- |
| `nk_elb_occbin_natural_rate_shock` | The large fall with and without the bound |
| `nk_elb_occbin_shock_size` | The responses to both falls, divided by the size of the fall |

```bash
julia --project=. build.jl nk_elb_occbin_natural_rate_shock
```

| In the quarter of the shock | Small fall | Large fall | Large fall without the bound |
| --- | --- | --- | --- |
| Output gap, percent | -0.64 | -5.65 | -1.93 |
| Inflation, percent a year | -2.12 | -10.85 | -6.37 |
| Interest rate, percent a year | 0.84 | 0 | -5.53 |

[`../../models/elb_piecewise_linear/`](../../models/elb_piecewise_linear/README.md) has the same
algorithm in Julia. `../../test/test_nk_elb_occbin.jl` checks that the two agree in every quarter, and
that the bound binds in the same quarters.
