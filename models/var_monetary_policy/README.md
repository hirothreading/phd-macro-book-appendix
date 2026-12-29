# Monetary policy shocks in recursive VARs

Two VARs estimated on US data with the code in `../var/`. In both, monetary policy shocks are the
part of the federal funds rate that the variables ordered before it and the lags do not explain.

## Stock and Watson (2001)

"Primer to DSGE Models", section "Another VAR example: Stock and Watson (2001)". File: `stock_watson.jl`.

| | |
| --- | --- |
| Variables | Inflation, $400\ln(P_t/P_{t-1})$, where $P_t$ is the chain-weighted GDP price index (`GDPCTPI`); the unemployment rate (`UNRATE`); the federal funds rate (`FEDFUNDS`). The rates are averages of monthly values |
| Sample | 1960Q1 to 2000Q4, with the quarters of 1959 as lags |
| Lags | 4, and a constant |
| Bands | One standard error on each side, from the bootstrap |

All of this follows the paper, except that the paper does not say how it computes its standard
errors.

- `var_recursive_inflation_first`: the paper's ordering, inflation, unemployment, interest rate
  (its Figure 1).
- `var_recursive_interest_rate_first`: the reverse ordering, which is not in the paper. It follows
  Karl Whelan's lecture notes (2016).

**Differences from the paper.** The data are today's, not those of 2001. The first figure can be
compared with the variance decomposition in Table 1 of the paper. The standard errors of the
one-quarter forecasts are 0.96 for inflation, 0.24 for unemployment and 0.87 for the interest rate
(0.96, 0.23 and 0.85 in the paper). After 12 quarters, the interest rate shock accounts for 2, 17 and
24 percent of the forecast error variances (2, 18 and 25 percent in the paper).

## Christiano, Eichenbaum and Evans (1999)

"Building a Monetary DSGE Model", section "Model-based approach". File: `christiano_eichenbaum_evans.jl`. Figure:
`var_monetary_policy_shock`.

| | |
| --- | --- |
| Variables, in this order | Real GDP (`GDPC1`), the GDP deflator (`GDPDEF`), the change in commodity prices (`PPICRM`), the federal funds rate (`FEDFUNDS`), non-borrowed reserves plus extended credit (`BOGNONBR` + `EXTENDNS`), total reserves (`TRARR`), and money (`M1SL` or `M2SL`). All in logs except the funds rate and commodity prices |
| Sample | 1965Q3 to 1995Q2, with the four quarters before as lags |
| Lags | 4, and a constant |
| Bands | 95 percent: the 12th lowest and the 12th highest of 500 bootstrap draws |

This is the paper's benchmark with the federal funds rate as the policy instrument ("FF policy
shock"; Figure 2, first column). As in the paper, the responses of the funds rate, GDP and the
deflator come from the VAR with M1, and the response of M2 from the same VAR with M2 in the place of
M1.

**Differences from the paper.**

- *Commodity prices.* The paper uses the smoothed change in an index of sensitive commodity
  prices, a component of the index of leading indicators, which is not on FRED. We use the
  log change of the quarterly average of the producer price index for crude materials. With
  the index for all commodities instead, GDP falls by at most 0.47 percent too, one quarter later.
- *Extended credit.* FRED's series starts in May 1975. Before, we set extended credit to zero.
- *Vintage.* The data are today's. A policy shock of one standard deviation is 0.76 percentage
  points in the VAR with M1; the paper reports 0.71. It is 0.90 in the VAR with M2.
- The point estimates can lie close to an edge of the band. The paper has this too and explains it
  by bias in the estimated responses (its footnote 23).
