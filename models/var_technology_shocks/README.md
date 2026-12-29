# Technology shocks and hours: a VAR with a long-run restriction

"Primer to DSGE Models", section "Long-run restrictions and the Blanchard-Quah method". The VAR of Galí (1999), estimated
on US data with the code in `../var/`. The model is in `gali.jl`.

$$\mathbf{Z}_t = \begin{bmatrix}\Delta\ln(y_t/h_t)\\ \Delta\ln(h_t)\end{bmatrix}, \qquad
\mathbf{D} = \begin{bmatrix}d_{11} & 0\\ d_{21} & d_{22}\end{bmatrix}$$

$\mathbf{D}$ holds the long-run effects of the shocks. The zero says that only the first shock, the
technology shock, affects productivity in the long run.

| | |
| --- | --- |
| Variables | Growth of productivity and of hours. Hours are those worked in the non-farm business sector (`HOANBS`), and productivity is real GDP (`GDPC1`) divided by hours |
| Sample | 1948Q1 to 1994Q4 for the levels. Growth starts one quarter later, and the regressions four quarters after that |
| Lags | 4, and a constant |
| Bands | Two standard errors on each side, from the bootstrap |

## Output

- `var_long_run_technology_shock` and `var_long_run_nontechnology_shock`: responses of the levels
  of productivity, output and hours, in percent, to shocks of one standard deviation. They
  correspond to Figure 2 of the paper. The growth rates are cumulated, and output is the sum of
  productivity and hours.

## Differences from the paper

- *Hours.* The paper uses employee hours in non-agricultural establishments, from the Citibase
  database, which is not on FRED. It divides GDP by these hours, and so do we.
- *Vintage.* The data are today's. The correlation of productivity growth and hours growth is
  -0.24 (-0.26 in the paper). Conditional on technology shocks it is -0.84 (-0.82), and
  conditional on non-technology shocks 0.36 (0.26). Hours fall by up to 0.7 percent after a technology
  shock, against somewhat less than 0.5 percent in the paper.
- *Bands.* The paper draws from the estimated asymptotic distribution of the coefficients. We
  use the bootstrap.
