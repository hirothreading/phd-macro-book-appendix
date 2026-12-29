# New Keynesian model with sticky prices and sticky wages

"Labour Market Rigidities in the New Keynesian Model", section "Labour Market Rigidities in the New Keynesian Model". Firms set prices and
households set wages as in Calvo (1983). The model and its calibration follow Eric Sims's
lecture notes (2017), which build on Erceg, Henderson and Levin (2000). The same model in
Dynare is in [`../../dynare/nk_sticky_wages/`](../../dynare/nk_sticky_wages/README.md).

## Equations

The log-linear system of the chapter's section "Log-linearisation", around a steady state with
zero inflation:

$$\hat{y}_t = \mathrm{E}_t\hat{y}_{t+1} - \frac{1}{\sigma}(\hat{i}_t - \mathrm{E}_t\hat{\pi}_{t+1}),
\qquad \hat{y}_t = \hat{a}_t + \hat{n}_t,
\qquad \widehat{mc}_t = \hat{w}_t - \hat{a}_t$$

$$\hat{\pi}_t = \beta\mathrm{E}_t\hat{\pi}_{t+1} + \frac{(1-\phi_p)(1-\phi_p\beta)}{\phi_p}\widehat{mc}_t,
\qquad \hat{\pi}^w_t = \beta\mathrm{E}_t\hat{\pi}^w_{t+1}
- \frac{(1-\phi_w)(1-\phi_w\beta)}{\phi_w(1+\epsilon_w\varphi)}\hat{\mu}^w_t$$

$$\hat{\mu}^w_t = \hat{w}_t - \widehat{mrs}_t,
\qquad \widehat{mrs}_t = \varphi\hat{n}_t + \sigma\hat{y}_t,
\qquad \hat{\pi}^w_t = \hat{w}_t - \hat{w}_{t-1} + \hat{\pi}_t$$

$$\hat{i}_t = \rho_i\hat{i}_{t-1} + (1-\rho_i)\phi_\pi\hat{\pi}_t + \epsilon_{i,t},
\qquad \hat{a}_t = \rho_a\hat{a}_{t-1} + \epsilon_{a,t}$$

The real wage is $\hat{w}_t$. The price markup is $-\widehat{mc}_t$, the wage markup is
$\hat{\mu}^w_t$, and the output gap is $\tilde{y}_t = \hat{y}_t - \frac{1+\varphi}{\sigma+\varphi}\hat{a}_t$.

## Calibration

The table "Parameter Values" of the chapter. A period is a quarter.

| Parameter | In the code | Value | |
| --- | --- | --- | --- |
| $\epsilon_p$, $\epsilon_w$ | `ϵp`, `ϵw` | 10 | Elasticities of substitution between goods and between types of labour |
| $\phi_p$, $\phi_w$ | `ϕp`, `ϕw` | 0.75 | Calvo parameters for prices and wages |
| $\beta$ | `β` | 0.99 | Discount factor |
| $\sigma$ | `σ` | 1 | Coefficient of relative risk aversion |
| $\varphi$ | `φ` | 1 | Inverse Frisch elasticity of labour supply |
| $\rho_a$ | `ρa` | 0.95 | Persistence of technology |
| $\rho_i$ | `ρi` | 0.8 | Interest rate smoothing |
| $\phi_\pi$ | `ϕπ` | 1.5 | Response of the interest rate to inflation |
| | `TECHNOLOGY_SHOCK_SD` | 1 percent | Standard deviation of the technology shock |
| | `INTEREST_RATE_SHOCK_SD` | 0.25 percent | Standard deviation of the interest rate shock |

The weight of labour in utility, $\psi$, is 1 in the chapter. It affects only the level of
the steady state, so the code does not need it.

## Solution

`model.jl` lists the equations and solves them with `solve_linear_re`. With $\phi_p = 0$ or
$\phi_w = 0$ prices or wages are exactly flexible: the markup is constant, and the inflation
rate is no longer a jump variable.

`welfare.jl` computes the expected loss in a single period,

$$\frac{1}{2}\left[\frac{\kappa}{\epsilon_p}\mathrm{var}(\tilde{y}_t) + \mathrm{var}(\hat{\pi}_t)
+ \frac{\lambda_p}{\lambda_w}\frac{\epsilon_w}{\epsilon_p}\mathrm{var}(\hat{\pi}^w_t)\right],$$

from the unconditional variances with technology shocks only. A targeting rule keeps its target
at zero at every date.

## Output

| ID | Content |
| --- | --- |
| `nk_sticky_wages_technology_irfs` | Responses to a technology shock |
| `nk_sticky_wages_monetary_irfs` | Responses to an interest rate shock |
| `nk_sticky_wages_technology_by_rigidity` | Technology shock: both rigidities, only sticky prices, only sticky wages |
| `nk_sticky_wages_monetary_by_rigidity` | The same comparison for the interest rate shock |
| `nk_sticky_wages_markups` | The price markup and the wage markup in the three cases |
| `nk_sticky_wages_welfare_losses` | Table: losses under four monetary policies |

`plots.jl` draws the figures that compare the three cases. The shock hits in period 0, and all
responses are in percent. Inflation and interest rates are quarterly rates.

## Differences from Sims (2017)

- The interest rate rule in the nonlinear equations of the chapter is in terms of the net rate.
  Here it is in terms of the log of the gross rate, as in the chapter's log-linear system. No
  response differs between the two by more than 0.03 percentage points.
- The weight on wage inflation in the loss function there has $\kappa$ in place of
  $\lambda_p$, the loss has no factor $\frac{1}{2}$ and has a negative sign, and the shock is ten
  times as large. With these conventions `welfare.jl` gives his losses for the three targeting
  rules: 1.0021, 0.0010 and 0.0010. His Taylor rule also responds to the output gap.
