# New Keynesian model with sticky prices and sticky wages

"Labour Market Rigidities in the New Keynesian Model". The book's figures and its table of welfare
losses come from the Julia solution in
[`../../models/nk_sticky_wages/`](../../models/nk_sticky_wages/README.md), whose README also explains
the sources and the differences from them. This is the same model in Dynare, and the two agree:
`../../test/test_dynare_new_keynesian.jl` compares them.

## Equations

`nk_sticky_wages.mod` has the 10 equations of the chapter's section "Log-linearisation" and three
definitions.

| Equation | |
| --- | --- |
| Dynamic IS equation | y = E y(+1) - (1/σ)(i - E π(+1)) |
| Real marginal cost | mc = w - a |
| Production function | y = a + n |
| Price Phillips curve | π = λ_p mc + β E π(+1), with λ_p = (1 - ϕ_p)(1 - ϕ_p β)/ϕ_p |
| Wage Phillips curve | πʷ = -λ_w μʷ + β E πʷ(+1), with λ_w = (1 - ϕ_w)(1 - ϕ_w β)/[ϕ_w (1 + ϵ_w φ)] |
| Wage markup | μʷ = w - mrs |
| Marginal rate of substitution | mrs = φ n + σ y |
| Wage inflation | πʷ = w - w(-1) + π |
| Interest rate rule | i = ρ_i i(-1) + (1 - ρ_i) ϕ_π π + ϵ_i |
| Technology | a = ρ_a a(-1) + ϵ_a |
| Definitions | μᵖ = -mc, ỹ = y - (1 + φ)/(σ + φ) a, r = i - E π(+1) |

Macro variables choose the case:

| | |
| --- | --- |
| `STICKY_PRICES=0` | mc = 0 replaces the price Phillips curve |
| `STICKY_WAGES=0` | μʷ = 0 replaces the wage Phillips curve |
| `POLICY=0` | The interest rate rule |
| `POLICY=1`, `2`, `3` | π = 0, πʷ = 0 or ỹ = 0 replaces the interest rate rule |

## Calibration

The table "Parameter Values" of the chapter, for a quarterly model.

| ϵ_p, ϵ_w | ϕ_p, ϕ_w | β | σ | φ | ρ_a | ρ_i | ϕ_π |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 10 | 0.75 | 0.99 | 1 | 1 | 0.95 | 0.8 | 1.5 |

The standard deviations are 1 percent for the technology shock and 0.25 percentage points for the
interest rate shock.

## Run

`run_nk_sticky_wages` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)). It
solves six cases. Dynare warns that some parameters are not used in the model: they enter only
through λ_p and λ_w, only in the loss function, or only in equations that the case leaves out.

### Impulse responses

The files are `technology_<case>_irfs.csv` and `interest_rate_<case>_irfs.csv` in `results/`, where
`<case>` is `both_sticky`, `only_prices_sticky` or `only_wages_sticky`. The responses are to a shock
of one standard deviation in period 0 and run to period 20. They are in percent. Inflation and
interest rates are quarterly rates, in percentage points.

| Column | |
| --- | --- |
| `period` | Quarters since the shock |
| `y`, `n`, `y_gap`, `a` | Output, hours, output gap, technology |
| `w`, `mrs`, `mc` | Real wage, marginal rate of substitution, real marginal cost |
| `mu_p`, `mu_w` | Price markup, wage markup |
| `pi`, `pi_w` | Price inflation, wage inflation |
| `i`, `r` | Nominal and real interest rate |

### Welfare losses

`welfare_losses.csv` has the variances of the output gap, price inflation and wage inflation
(`var_y_gap`, `var_pi` and `var_pi_w`, in percent squared), and the expected loss in a single period
(`loss`, in squared log points). The variances are Dynare's theoretical moments with technology
shocks only. The losses are those of the table in the book:

| Policy | Loss × 10⁵ |
| --- | --- |
| `taylor_rule` | 2.64 |
| `price_inflation_targeting` | 444.62 |
| `wage_inflation_targeting` | 0.52 |
| `gap_targeting` | 0.47 |
