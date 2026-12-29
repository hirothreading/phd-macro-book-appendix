# Inflation persistence: the autocorrelations implied by a VAR

"The New Keynesian DSGE Model", section "The inflation persistence problem". The VAR of Fuhrer and Moore, estimated on US data
with `../var/svar.jl`, because the variables have different numbers of lags. The model is in
`fuhrer_moore.jl`.

| | |
| --- | --- |
| Variables | Inflation, $4\Delta p_t$, where $p_t$ is the log of the deflator of non-farm business output (`IPDNBS`); the 3-month Treasury bill rate (`TB3MS`); the output gap, the deviation of the log of non-farm business output per person (`OUTNFB`, `B230RC0Q173SBEA`) from a linear trend fitted over 1959Q1 to 1990Q4 |
| Sample | 1965Q1 to 1990Q4, with the quarters of 1964 as lags |
| Lags | 4 of inflation and the output gap, 3 of the bill rate, and a constant |

The published paper (*Quarterly Journal of Economics*, 1995) is not freely available, so the
definitions, the sample and the lags are those of its working paper: "Inflation Persistence",
Finance and Economics Discussion Series 93-17, Board of Governors of the Federal Reserve System, 1993.
It does not say which measure of population it uses; we use total population.

## Output

- `var_inflation_output_autocorrelations`: the autocorrelations of inflation and the output gap,
  and their correlations with each other's lags. The VAR implies them: $\boldsymbol\Gamma_0$, the
  covariance matrix of $(\mathbf{Z}_t, \dots, \mathbf{Z}_{t-3})$, solves
  $\boldsymbol\Gamma_0 = \mathbf{F}\boldsymbol\Gamma_0\mathbf{F}^\top + \boldsymbol\Omega$, where $\mathbf{F}$ is the
  companion matrix, and the covariance with lag $k$ is $\mathbf{F}^k\boldsymbol\Gamma_0$. No
  identifying assumption is needed.

## Differences from the paper

The data are today's, and inflation is a little less persistent in them. Its autocorrelation is
positive up to a lag of 10 quarters, and close to 15 in the figures of the working paper and of
the published paper. The largest root of the VAR has a modulus of 0.89 (0.94 in the working paper).
The shape is the same: inflation is most strongly correlated with output six quarters earlier, and
high inflation is followed by low output. If the sample and the trend end in 1993Q4, the autocorrelation of
inflation still turns negative after 10 quarters. If the sample also starts earlier, in 1960Q1, it is positive
up to a lag of 15 quarters.
