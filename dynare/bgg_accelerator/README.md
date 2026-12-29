# The financial accelerator (Bernanke, Gertler and Gilchrist, 1999)

"Financial Frictions", section "The financial accelerator". The book's figures come from the Julia
solution in [`../../models/bgg_accelerator/`](../../models/bgg_accelerator/README.md), whose README
also explains the sources and the differences from them. This is the same model in Dynare, and the
two agree: `../../test/test_dynare_new_keynesian.jl` compares them.

## Equations

`bgg_accelerator.mod` has the 15 log-linear equations of the chapter's section "Linearised model"
and the definition of the premium. K is capital at the end of the period, so K(-1) is the stock
that produces in t, the chapter's K_t.

| Equation | |
| --- | --- |
| Resource constraint | Y = (C/Y) C + (I/Y) I + (G/Y) G + (Cᵉ/Y) Cᵉ, with steady-state shares in brackets |
| Consumption Euler equation | C = E C(+1) - r |
| Consumption of entrepreneurs | Cᵉ = N |
| External finance premium | E rᵏ(+1) - r = -υ [N - (Q + K)] |
| Return on capital | rᵏ = (1 - ϵ)(Y - K(-1) - X) + ϵ Q - Q(-1) |
| Price of capital | Q = φ (I - K(-1)) |
| Production function | Y = A + α K(-1) + (1 - α)Ω H |
| Labour market | Y - H - X - C = H/η |
| New Keynesian Phillips curve | π = -κ X + β E π(+1), with κ = (1 - θ)(1 - θβ)/θ |
| Capital | K = δ I + (1 - δ) K(-1) |
| Net worth | N = γ (RK/N) (rᵏ - r(-1)) + r(-1) + N(-1) + ϵ_n, with steady-state values in brackets |
| Interest rate rule | rⁿ = ρ rⁿ(-1) + ζ π(-1) + s_r ϵ_r |
| Fisher equation | rⁿ = r + E π(+1) |
| Productivity | A = ρ_a A(-1) + s_a ϵ_a |
| Government spending | G = ρ_g G(-1) + s_g ϵ_g |

## Calibration

The table "Calibration of BGG Model" of the chapter, for a quarterly model.

| β | η | α | (1 - α)Ω | δ | C/Y | I/Y | G/Y | Cᵉ/Y | K/N | R |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.99 | 3 | 0.35 | 0.64 | 0.025 | 0.51 | 0.18 | 0.2 | 0.11 | 2 | 1/β |

| φ | γ | θ | ρ | ζ | ϵ | υ | ρ_a | ρ_g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.25 | 1 - 0.0272 | 0.75 | 0.9 | 0.11 | 0.96 | 0.2, or 0 without the accelerator | 1 or 0.95 | 0.95 |

The policy shock is s_r = -0.25/4 percentage points, a cut of 25 basis points at an annual rate. The
other three shocks are 1 percent.

## Unit roots

With ρ_a = 1 productivity is a random walk, and without the accelerator N - C is one for any ρ_a.
The impulse responses need no special option: Dynare counts a root of one as stable, and the
Blanchard-Kahn conditions hold in all four cases. Two things follow from the unit roots:

- In its table of moments Dynare prints `NaN` for the variables that are not stationary.
- `model_diagnostics`, which the file does not call, reports that the static model is singular. The
  steady state is not unique, because a permanent shock moves it. The deviations are taken from
  the steady state in which they are all zero.

Without the accelerator `model_diagnostics` also reports that the contemporaneous part of the dynamic
model is singular. This is harmless: with υ = 0 the premium equation, the interest rate rule and
the Fisher equation contain only two variables of the current period, r and rⁿ. The rule sets rⁿ, and
the other two then fix r and the expected values of rᵏ and π.

## Run

`run_bgg_accelerator` in MATLAB, with Dynare on the path (see [`../README.md`](../README.md)). It
changes υ and ρ_a and solves the model for each case. Dynare warns that θ is not used in the
model: it enters only through κ.

For each shock there are two files in `results/`, `<shock>_accelerator_irfs.csv` (υ = 0.2) and
`<shock>_no_accelerator_irfs.csv` (υ = 0).

| `<shock>` | Shock in period 0 |
| --- | --- |
| `monetary_policy` | Cut in the policy rate |
| `productivity_permanent` | Productivity, ρ_a = 1 |
| `productivity_persistent` | Productivity, ρ_a = 0.95 |
| `government_spending` | Government spending |
| `net_worth` | Net worth of entrepreneurs |

The responses run to period 12.

| Column | |
| --- | --- |
| `period` | Quarters since the shock |
| `Y`, `C`, `I`, `G`, `C_e`, `H` | Output, consumption, investment, government spending, consumption of entrepreneurs and hours, in percent |
| `N`, `Q`, `X`, `A` | Net worth, price of capital, markup and productivity, in percent |
| `K` | Capital that produces in the period, in percent; the script moves Dynare's series by one period |
| `r`, `r_n`, `r_k`, `premium`, `pi` | Real and nominal interest rate, return on capital, external finance premium and inflation, in percentage points at an annual rate: four times the model's quarterly rates |
