# The financial accelerator (Bernanke, Gertler and Gilchrist, 1999)

"Financial Frictions", section "The financial accelerator". A New Keynesian model in which entrepreneurs borrow to
buy the whole capital stock. The more they borrow relative to their net worth, the higher the
premium that they pay over the risk-free rate. The model and its calibration follow Eric Sims's
lecture notes (2020) on Bernanke, Gertler and Gilchrist (BGG). The same model in Dynare is in
[`../../dynare/bgg_accelerator/`](../../dynare/bgg_accelerator/README.md).

## Equations

The log-linear system of the chapter's section "Linearised model". $\hat{K}_t$ is the capital
stock that produces in $t$.

$$\hat{Y}_t = \frac{\bar{C}}{\bar{Y}}\hat{C}_t + \frac{\bar{I}}{\bar{Y}}\hat{I}_t
+ \frac{\bar{G}}{\bar{Y}}\hat{G}_t + \frac{\bar{C}^e}{\bar{Y}}\hat{C}^e_t,
\qquad \hat{C}_t = \mathrm{E}_t\hat{C}_{t+1} - \hat{r}_t,
\qquad \hat{C}^e_t = \hat{N}_t$$

$$\mathrm{E}_t\hat{r}^k_{t+1} - \hat{r}_t = -\upsilon[\hat{N}_t - (\hat{Q}_t + \hat{K}_{t+1})],
\qquad \hat{r}^k_t = (1-\epsilon)(\hat{Y}_t - \hat{K}_t - \hat{X}_t) + \epsilon\hat{Q}_t - \hat{Q}_{t-1},
\qquad \hat{Q}_t = \varphi(\hat{I}_t - \hat{K}_t)$$

$$\hat{Y}_t = \hat{A}_t + \alpha\hat{K}_t + (1-\alpha)\Omega\hat{H}_t,
\qquad \hat{Y}_t - \hat{H}_t - \hat{X}_t - \hat{C}_t = \eta^{-1}\hat{H}_t,
\qquad \hat{\pi}_t = -\kappa\hat{X}_t + \beta\mathrm{E}_t\hat{\pi}_{t+1}$$

$$\hat{K}_{t+1} = \delta\hat{I}_t + (1-\delta)\hat{K}_t,
\qquad \hat{N}_t = \gamma\frac{\bar{R}\bar{K}}{\bar{N}}(\hat{r}^k_t - \hat{r}_{t-1})
+ \hat{r}_{t-1} + \hat{N}_{t-1} + \epsilon_{n,t}$$

$$\hat{r}^n_t = \rho\hat{r}^n_{t-1} + \zeta\hat{\pi}_{t-1} + s_r\epsilon_{r,t},
\qquad \hat{r}^n_t = \hat{r}_t + \mathrm{E}_t\hat{\pi}_{t+1},
\qquad \hat{A}_t = \rho_a\hat{A}_{t-1} + s_a\epsilon_{a,t},
\qquad \hat{G}_t = \rho_g\hat{G}_{t-1} + s_g\epsilon_{g,t}$$

with $\kappa = (1-\theta)(1-\theta\beta)/\theta$. The external finance premium is
$\mathrm{E}_t\hat{r}^k_{t+1} - \hat{r}_t$.

## Calibration

The table "Calibration of BGG Model" of the chapter. A period is a quarter.

| Parameter | In the code | Value | |
| --- | --- | --- | --- |
| $\beta$ | `β` | 0.99 | Discount factor; the steady-state risk-free rate is $\bar{R} = 1/\beta$ |
| $\eta$ | `η` | 3 | Frisch elasticity of labour supply |
| $\alpha$ | `α` | 0.35 | Capital share |
| $(1-\alpha)\Omega$ | `labour_share` | 0.64 | Share of household labour |
| $\delta$ | `δ` | 0.025 | Depreciation |
| $\bar{C}/\bar{Y}$, $\bar{I}/\bar{Y}$, $\bar{G}/\bar{Y}$, $\bar{C}^e/\bar{Y}$ | `C_Y`, `I_Y`, `G_Y`, `Ce_Y` | 0.51, 0.18, 0.2, 0.11 | Shares of output |
| $\bar{K}/\bar{N}$ | `K_N` | 2 | Capital to net worth |
| $\varphi$ | `φ` | 0.25 | Capital adjustment cost |
| $\gamma$ | `γ` | 1 - 0.0272 | Survival probability of entrepreneurs |
| $\theta$ | `θ` | 0.75 | Calvo parameter |
| $\rho$, $\zeta$ | `ρ`, `ζ` | 0.9, 0.11 | Interest rate rule |
| $\epsilon$ | `ϵ` | 0.96 | Weight of the price of capital in the return on capital |
| $\upsilon$ | `υ` | 0.2 | Elasticity of the premium to leverage; 0 without the accelerator |
| $\rho_a$ | `ρa` | 1 | Persistence of productivity; 0.95 in one figure |
| $\rho_g$ | `ρg` | 0.95 | Persistence of government spending |

The policy shock is $-0.25/4$ percentage points, which lowers the annual interest rate by 25 basis points.
The shocks to productivity, government spending and net worth are 1 percent.

## Solution

`model.jl` lists the equations and solves them with `solve_linear_re`. Consumption, inflation
and the price of capital are the jump variables. The solver does not accept an expectation in an
equation that holds within the period, so the Fisher equation takes expected inflation from the
Phillips curve: $\mathrm{E}_t\hat{\pi}_{t+1} = (\hat{\pi}_t + \kappa\hat{X}_t)/\beta$.

Net worth responds on impact, because the return on capital does. Its lag is the state, and a
net worth shock is an impulse to that lag.

Without the accelerator $\hat{N}_t - \hat{C}_t$ is a random walk, so the effects of a temporary
shock do not die out completely.

## Output

Each figure shows output, investment, the nominal interest rate and the external finance
premium, with $\upsilon = 0.2$ and with $\upsilon = 0$. The shock hits in period 0. The interest
rate and the premium are annual rates.

| ID | Shock |
| --- | --- |
| `bgg_monetary_policy_irfs` | Cut in the policy rate |
| `bgg_productivity_permanent_irfs` | Productivity, $\rho_a = 1$ |
| `bgg_productivity_persistent_irfs` | Productivity, $\rho_a = 0.95$ |
| `bgg_government_spending_irfs` | Government spending |
| `bgg_net_worth_irfs` | Net worth of entrepreneurs |

`plots.jl` has the plot that the five scripts share.

## Differences from Sims (2020)

- $\bar{C}^e/\bar{Y}$ is 0.11 and not 0.12, so that the four shares of output sum to one.
- His figure for the permanent productivity shock is matched by $\rho_a \approx 0.999$. With
  $\rho_a = 1$ the responses are larger: output rises by 2.06 percent on impact, not 1.77.
- His figures show the premium as a quarterly rate and the interest rate as an annual rate.
- His net worth shock is not stated; his figure is matched by a shock of 0.5 percent.

## Differences from Bernanke, Gertler and Gilchrist (1999)

- The responses have the same shape as in their figures 3 and 4, but the accelerator adds more to
  output and investment. After the policy shock, output rises on impact by 1.29 percent with the
  accelerator and 0.60 percent without it. In their figure it rises by about 1.5 and 1.0.
- They have one version of the model with a delay in investment and one with two sectors. Neither
  is here.
