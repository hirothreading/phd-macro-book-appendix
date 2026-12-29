# The basic model of Iacoviello (2005)

"Financial Frictions", section "Collateral constraints and monetary policy (Iacoviello, 2005)", basic model.
Entrepreneurs borrow in nominal terms from patient households against the value of their
housing, and prices are sticky.

## Equations

The reduced log-linear system of the chapter, which is (L1) to (L9) in the paper with the real
interest rate:

$$\hat{c}'_t = \mathrm{E}_t\hat{c}'_{t+1} - \widehat{rr}_t, \qquad
\widehat{rr}_t = \hat{R}_t - \mathrm{E}_t\hat{\pi}_{t+1}, \qquad
\hat{b}_t = \mathrm{E}_t\hat{q}_{t+1} + \hat{h}_t - \widehat{rr}_t$$

$$\hat{\pi}_t = -\kappa\hat{X}_t + \beta\mathrm{E}_t\hat{\pi}_{t+1}, \qquad
\hat{R}_t = r_R\hat{R}_{t-1} + (1-r_R)\left[(1+r_\pi)\hat{\pi}_{t-1} + r_Y\hat{Y}_{t-1}\right]
+ \hat{e}_{R,t}$$

$$\hat{q}_t = (1-m\beta)(\hat{c}_t-\mathrm{E}_t\hat{c}_{t+1})
+ (1-\gamma_e)(\mathrm{E}_t\hat{Y}_{t+1}-\mathrm{E}_t\hat{X}_{t+1}-\hat{h}_t)
- m\beta\widehat{rr}_t + \gamma_e\mathrm{E}_t\hat{q}_{t+1}$$

$$\hat{q}_t = \hat{c}'_t + \iota\hat{h}_t - \beta\mathrm{E}_t\hat{c}'_{t+1}
+ \beta\mathrm{E}_t\hat{q}_{t+1}, \qquad
\hat{Y}_t = \frac{\eta\upsilon}{\eta-(1-\upsilon)}\hat{h}_{t-1}
- \frac{1-\upsilon}{\eta-(1-\upsilon)}(\hat{X}_t+\hat{c}'_t)$$

$$\hat{Y}_t = \frac{\bar{c}}{\bar{Y}}\hat{c}_t + \frac{\bar{c}'}{\bar{Y}}\hat{c}'_t, \qquad
\frac{\bar{c}}{\bar{Y}}\hat{c}_t = \frac{\bar{b}}{\bar{Y}}\hat{b}_t
- \frac{\bar{q}\bar{h}}{\bar{Y}}(\hat{h}_t-\hat{h}_{t-1})
- \frac{\bar{b}}{\beta\bar{Y}}(\hat{R}_{t-1}+\hat{b}_{t-1}-\hat{\pi}_t)
+ \frac{\upsilon}{\bar{X}}(\hat{Y}_t-\hat{X}_t)$$

where $\gamma_e = m\beta+(1-m)\gamma$, $\iota = (1-\beta)\bar{h}/\bar{h}'$ and
$\kappa = (1-\theta)(1-\theta\beta)/\theta$. The multiplier on the borrowing constraint follows
from the entrepreneurs' Euler equation.

## Calibration

The values of the chapter, from section II.F of the paper; the markup is the one of its full
model. A period is a quarter.

| Parameter | In the code | Value | |
| --- | --- | --- | --- |
| $\beta$, $\gamma$ | `β`, `γ` | 0.99, 0.98 | Discount factors of patient households and entrepreneurs |
| $\upsilon$ | `υ` | 0.03 | Elasticity of output with respect to housing |
| $j$ | `j` | 0.1 | Weight of housing in utility |
| $m$ | `m` | 0.89 | Loan-to-value ratio |
| $\eta$ | `η` | 1.01 | Labour supply, almost perfectly elastic |
| $\theta$ | `θ` | 0.75 | Calvo parameter |
| $\bar{X}$ | `X` | 1.05 | Steady-state markup |
| $r_R$, $r_\pi$, $r_Y$ | `r_R`, `r_π`, `r_Y` | 0.73, 0.27, 0 | Interest rate rule |
| $\hat{e}_{R,0}$ | `POLICY_SHOCK` | 0.29 percent | Policy shock, at a quarterly rate |

Entrepreneurs hold 20 percent of the housing stock in the steady state, as in the paper.

## Solution

`equations` in `model.jl` lists the system, and `solve_linear_re` solves it.

A Dynare version of the model, from the nonlinear equations, is in
[`../../dynare/iacoviello_basic/`](../../dynare/iacoviello_basic/README.md).

## Output

| ID | Content |
| --- | --- |
| `iacoviello_basic_monetary_irfs` | Responses of the interest rate, output, inflation and the house price |
| `iacoviello_basic_cumulative_output` | Cumulative response of output |
| `iacoviello_basic_multiplier` | Response of the multiplier on the borrowing constraint |

The shock hits in quarter 0, and all responses are in percent. Inflation and the interest rate
are quarterly rates.

## Differences from the paper

Output falls by 4.39 percent in total over 40 quarters, and the sum levels off at 4.42 percent.
The paper reports 4.42 percent after 40 quarters for this case, the starred line of its Figure 2.
The figure here does not show the other two lines, which are economies without debt deflation and
without collateral effects.
