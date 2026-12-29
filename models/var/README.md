# Vector autoregressions: shared code

"Primer to DSGE Models", section "Vector autoregressions". The three folders `var_monetary_policy/`,
`var_technology_shocks/` and `var_inflation_persistence/` estimate VARs with this code.

| File | Content |
| --- | --- |
| `var.jl` | Impulse responses and bootstrap bands, computed with VARToolbox.jl |
| `plots.jl` | `response_grid`, a grid of impulse responses with shaded bands |
| `svar.jl` | The same estimation and identification in 61 lines, with nothing beyond the standard library: the listing in the book |
| `autocorrelations.jl` | Loads `svar.jl` and adds the autocorrelations that a VAR implies |

[VARToolbox.jl](https://github.com/hirothreading/VARToolbox.jl) is the Julia version of Ambrogio
Cesa-Bianchi's [VAR Toolbox](https://github.com/ambropo/VAR-Toolbox) for MATLAB. It is in Julia's
General registry, and `Pkg.instantiate()` installs it with the other packages (version 0.2.0). It
estimates the VARs in `var_monetary_policy/` and `var_technology_shocks/`, identifies the shocks and
computes the responses.

`svar.jl` is there to be read. It also estimates the VAR in `var_inflation_persistence/`, whose
variables have different numbers of lags, which VARToolbox.jl does not allow. The tests check that
`svar.jl` and VARToolbox.jl agree.

## Equations

$$\mathbf{Z}_t = \mathbf{c} + \mathbf{B}_1\mathbf{Z}_{t-1} + \dots + \mathbf{B}_p\mathbf{Z}_{t-p}
+ \mathbf{e}_t, \qquad \mathbf{e}_t = \mathbf{C}\boldsymbol\epsilon_t, \qquad
\boldsymbol\Sigma = \mathrm{E}[\mathbf{e}_t\mathbf{e}_t^\top] = \mathbf{C}\mathbf{C}^\top$$

The structural shocks $\boldsymbol\epsilon_t$ are uncorrelated and have unit variance, so every
response is to a shock of one standard deviation. The chapter writes the VAR with one lag and
without a constant. For the lag matrix we use $\mathbf{B}$, as in its section on long-run
restrictions; earlier it is $\mathbf{D}$.

- **Short-run restriction** (`"short"` in VARToolbox.jl, `recursive_identification` in `svar.jl`).
  $\mathbf{C}$ is lower triangular: the Cholesky factor of $\boldsymbol\Sigma$.
- **Long-run restriction** (`"long"`, and `long_run_identification`). The long-run effects
  $\mathbf{D} = (\mathbf{I}-\mathbf{B})^{-1}\mathbf{C}$ are lower triangular. $\mathbf{D}$ is the Cholesky
  factor of $(\mathbf{I}-\mathbf{B})^{-1}\boldsymbol\Sigma((\mathbf{I}-\mathbf{B})^{-1})^\top$, and
  $\mathbf{C} = (\mathbf{I}-\mathbf{B})\mathbf{D}$. With several lags, $\mathbf{B}$ is here the sum
  $\mathbf{B}_1 + \dots + \mathbf{B}_p$.
- **Bands** (`bootstrap_responses`). 500 artificial samples are built from the estimated VAR and
  residuals drawn with replacement, and each is estimated again. The seed is fixed, so the bands are
  the same in every run with the same version of Julia. We do not use the toolbox's own bands
  (`VARirband`): they are percentiles, and some of our figures show standard errors or bands for
  cumulated responses. It also draws again when an artificial sample gives an explosive VAR, and we
  keep these draws.

`../../test/test_var.jl` tests all of this on simulated data, and compares `svar.jl` with
VARToolbox.jl on the data of the figures too, if they have been downloaded.

## Example

VARToolbox.jl can do more than the figures need. This is the VAR of Stock and Watson (2001), with
the toolbox's own bands and a variance decomposition. Start `julia --project=.` in the folder of
`build.jl`, after downloading the data:

```julia
include("models/var_monetary_policy/stock_watson.jl")
using VARToolbox

data = stock_watson_data((:inflation, :unemployment, :funds_rate))
var, options = VARmodel(data, 4)                      # four lags, and a constant
options = @set options.ident = "short"                # the recursive ordering
options = @set options.nsteps = 25                    # the quarter of the shock and 24 more

irf, var = VARir(var, options)                        # irf[step, variable, shock]
lower, upper, _, _ = VARirband(var, options)          # 95 percent bootstrap bands
decomposition, var = VARvd(var, options)              # decomposition[step, shock, variable]
round.(decomposition[12, 3, :])                       # the interest rate shock after 12 quarters
```

The last line gives the shares of the interest rate shock in the forecast error variances of the
three variables: 2, 17 and 24 percent, against 2, 18 and 25 percent in the paper. In all three arrays,
step 1 is the quarter of the shock.
