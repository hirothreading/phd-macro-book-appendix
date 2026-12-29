# Models solved in Julia

One folder per model. In each, `model.jl` has the parameters, the steady state and the
solution, and returns numbers. The other scripts draw one figure each, named after the figure's
ID, and only plot.

| Folder | Model | Chapter |
| --- | --- | --- |
| `growth_deterministic/` | Neoclassical growth model without shocks: linearised, and by value function iteration | 7 |
| `growth_stochastic/` | The same model with TFP shocks, linearised | 7 |
| `miu_money_demand/` | Money demand in the money-in-the-utility-function model and the welfare cost of inflation | 10 |
| `nk_trend_inflation/` | Steady state of the New Keynesian model with trend inflation: price dispersion and marginal cost | 11 |
| `prior_densities/` | Densities of the priors used in the estimation example | 11 |
| `nk_determinacy/` | Determinacy region of the New Keynesian model under a Taylor rule | 12 |
| `nk_optimal_policy/` | Optimal policy after a cost-push shock, under discretion and commitment | 13 |
| `nk_taxes_debt/` | Optimal monetary and fiscal policy with distortionary taxes and government debt, following Ferrero (2012) | 13 |
| `var/` | Code shared by the vector autoregressions: impulse responses and bootstrap bands with VARToolbox.jl; a short version of estimation and identification to read | 5, 10, 11 |
| `var_monetary_policy/` | Recursive VARs: inflation, unemployment and the interest rate; the monetary policy shock of Christiano, Eichenbaum and Evans | 5, 10 |
| `var_technology_shocks/` | Long-run identification of technology shocks, following Galí (1999) | 5 |
| `var_inflation_persistence/` | Autocorrelations of inflation and output implied by a VAR, following Fuhrer and Moore | 11 |
| `elb_coherency/` | The lower bound on the interest rate in a flexible-price and in the New Keynesian model with a two-state shock: all minimum state variable solutions, and the test for whether there is exactly one | 14 |
| `elb_two_period/` | The lower bound in a two-period New Keynesian model: optimal policy under discretion and commitment, and five interest rate rules | 14 |
| `elb_two_state/` | Optimal policy with a two-state real rate and a lower bound, under discretion and commitment | 14 |
| `elb_perfect_foresight/` | Optimal policy at the lower bound when the path of the real rate is known, under discretion and commitment, following Galí (2015) | 14 |
| `elb_gradualism/` | Interest rate smoothing under discretion in a two-period model with the effective lower bound | 14 |
| `forward_guidance/` | Announced interest rate changes with and without discounting, and optimal policy under commitment with a lower bound | 14 |
| `elb_piecewise_linear/` | The piecewise-linear method of Guerrieri and Iacoviello (2015) for the New Keynesian model with a lower bound: guess and verify the periods at the bound. Compared with Dynare's OccBin | 14 |
| `elb_fiscal_policy/` | Government spending in the New Keynesian model with the lower bound: the spending multiplier in each minimum state variable solution, and a rule for the growth of spending that leaves exactly one solution | 14 |
| `elb_unconventional_policy/` | The New Keynesian model at the lower bound when demand depends on a weighted average of the policy rate and the rate that the rule would set: when there is exactly one minimum state variable solution | 14 |
| `disaster_risk/` | Real business cycle model with time-varying disaster risk and Epstein-Zin preferences, solved globally | 16 |
| `bgg_accelerator/` | The financial accelerator of Bernanke, Gertler and Gilchrist, linearised, with and without the accelerator | 17 |
| `kiyotaki_moore/` | Credit cycles: the simple Kiyotaki-Moore model, linearised | 17 |
| `iacoviello_basic/` | Basic model of Iacoviello (2005), log-linearised | 17 |
| `nk_sticky_wages/` | New Keynesian model with sticky prices and wages, linearised; welfare losses under four policies | 15 |

The linear models are solved by `solve_linear_re` in `../src/linear_re.jl`, with the method in
`../src/blanchard_kahn.jl`. The tests in `../test/` compare the solutions with closed forms and
with the numbers in the book. From the folder of `build.jl`:

```bash
julia --project=. test/runtests.jl
```
