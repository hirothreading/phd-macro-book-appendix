# Code for the macroeconomics textbook

This is the code for the figures and computed tables in *Macroeconomics: Aggregate
Fluctuations, Dynamic Stochastic General Equilibrium Models, and Monetary Economics* by David
Murakami: the plots of data, the models solved in Julia, the Dynare models, and the linear
models solved once more with DSGE.jl.

**New to Julia, FRED or Dynare? Start with the step-by-step guide:
[`GETTING_STARTED.md`](GETTING_STARTED.md).** It explains how to install everything, how to get a
free API key for the data, and how to run the models. The rest of this page is a summary.

## Set up

Install the latest [Julia](https://julialang.org/downloads/), version 1.13 (we use 1.13.6). All commands on this page
are run from the folder of this README. First install the packages at the versions recorded in
`Manifest.toml`:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Get the data

The FRED data are not in the repository (the few other files that we may pass on are in
`data/other/`): you download them from
[FRED](https://fred.stlouisfed.org), the database of the Federal Reserve Bank of St. Louis. Get
a free [API key](https://fred.stlouisfed.org/docs/api/api_key.html), then download everything
the figures need with one command:

```bash
export FRED_API_KEY="your key"
julia --project=. build.jl --download
```

The files go to `data/fred/`. After that, building works offline and without the key. To
download only the series that one figure uses, add its ID to the command. Without the FRED data, the
models still build, except the vector autoregressions and the figures that compare a model with
data.

Three figures of US forecasts and expectations also use two files made from workbooks of the
Federal Reserve Bank of Philadelphia, which are not in the repository. The command above does not
make them: you download the workbooks and run `data/make_spf_files.py`, a Python 3 script, as
[`data/README.md`](data/README.md#spf) describes. Without the two files the build leaves these
three figures out, and the tests that need them are skipped.

The figures in the book use data downloaded on 25 December 2026 (the policy rates of the chapter on the effective lower bound on 27 December). Statistical agencies revise
their data, so yours may differ slightly. [`data/README.md`](data/README.md) lists every series
with its source and terms of use.

## Build

```bash
julia --project=. build.jl                        # everything
julia --project=. build.jl us_gdp_hp_deviations   # one figure
julia --project=. build.jl ch01                   # one chapter
julia --project=. build.jl --list                 # what there is
```

Figures go to `output/figures/<id>.pdf` and tables to `output/tables/<id>.tex`. The build
leaves out what needs data that you have not downloaded or made, and says so at the end.

To work on a figure interactively, start `julia --project=.` and run:

```julia
include("figures/us_gdp_hp_deviations.jl")
build_figure()
```

## Where things are

| Path | Content |
| --- | --- |
| `registry.toml` | One entry per figure or table: its script, chapter, label and data |
| `build.jl` | The build command |
| `src/` | `BookCode`, the module of functions that the scripts share |
| `figures/` | Figures drawn from data, one script each |
| `models/` | Models solved in Julia, one folder each: the model, and one script per figure |
| `dynare/` | Models solved in Dynare, one folder each: the `.mod` file, a MATLAB script that writes the results as CSV files, and Julia scripts that draw the figures from those files. A model that is also solved in Julia in `models/` has the same folder name here, and the tests check that the two solutions agree (the OccBin example `nk_elb_occbin/` is compared with `models/elb_piecewise_linear/`) |
| `dsge/` | The linear models solved once more with `gensys` of the New York Fed's DSGE.jl, one folder each, with saved results. It has its own list of packages and is not needed for the figures: see [`dsge/README.md`](dsge/README.md) |
| `test/` | Tests of the shared solver and of the numbers the book prints; run `julia --project=. test/runtests.jl` |
| `data/` | The list of data series, the files that you download (`data/fred/`, `data/spf/`), and the few files whose terms allow us to include them (`data/other/`) |
| `output/` | What the build produces |

| Chapter | Topic | Folder |
| --- | --- | --- |
| 1 | Introduction: US business cycles and growth facts | `figures/` |
| 5 | A primer on DSGE models: oil prices and vector autoregressions | `figures/`, `models/var/`, `models/var_monetary_policy/`, `models/var_technology_shocks/` |
| 6 | The real business cycle model | `dynare/rbc_baseline/`, `dynare/rbc_log_leisure/` |
| 7 | Solving DSGE models: the growth model | `models/growth_deterministic/`, `models/growth_stochastic/` (Dynare versions in `dynare/` under the same names) |
| 8 | The labour market: unemployment rates and the Beveridge curve | `figures/` |
| 9 | Habits, adjustment costs and investment-specific technology | `dynare/rbc_habits/`, `dynare/rbc_investment_shocks/` |
| 10 | A monetary DSGE model: US money, prices and interest rates; the welfare cost of inflation | `figures/`, `models/miu_money_demand/`, `models/var_monetary_policy/` |
| 11 | The New Keynesian model: US data and the natural rate; Calvo pricing; trend inflation; priors | `figures/`, `dynare/nk_calvo/`, `dynare/smets_wouters_2007/`, `models/nk_trend_inflation/`, `models/prior_densities/`, `models/var_inflation_persistence/` |
| 12 | Determinacy and interest rate rules | `models/nk_determinacy/` |
| 13 | Optimal monetary policy | `models/nk_optimal_policy/`, `models/nk_taxes_debt/`, `dynare/nk_optimal_policy/` |
| 14 | The effective lower bound: US, euro area, UK and Japanese policy rates; existence and number of solutions; optimal policy and rules; delegation and gradualism; forward guidance; US forecasts and expectations; the piecewise-linear solution method and OccBin; fiscal and unconventional policy | `figures/`, `models/elb_coherency/`, `models/elb_two_period/`, `models/elb_two_state/`, `models/elb_perfect_foresight/`, `models/elb_gradualism/`, `models/forward_guidance/`, `dynare/nk_elb_occbin/`, `models/elb_piecewise_linear/`, `models/elb_fiscal_policy/`, `models/elb_unconventional_policy/` |
| 15 | Labour market rigidities in the New Keynesian model | `models/nk_sticky_wages/`, `dynare/nk_sticky_wages/` |
| 16 | Interest rates and asset prices: disaster risk and business cycles | `models/disaster_risk/` |
| 17 | Financial frictions: the financial accelerator, credit cycles, housing collateral | `models/bgg_accelerator/`, `models/kiyotaki_moore/`, `models/iacoviello_basic/`, `dynare/iacoviello_full/` (Dynare versions of the first three in `dynare/` under the same names) |
| 18 | Financial crises: balance sheets, leverage, policy rates and central bank assets; the liquidity model of Del Negro, Eggertsson, Ferrero and Kiyotaki | `figures/`, `dynare/defk_liquidity/` |

## Add a figure

1. Choose an ID that describes the content and not the chapter, in lower case with underscores.
2. Write `figures/<id>.jl`. It starts with a comment that says what the figure shows, and
   defines `build_figure()`, which returns the figure. The build saves it.
3. Add an entry `[<id>]` to `registry.toml`.
4. If it uses a new FRED series, list the series in the entry, run
   `build.jl --download <id>`, and add the series to `data/README.md`.

A computed table works the same way: `kind = "table"`, and `build_table()` returns the text of
the table, which `latex_tabular` can write.

## Licence

The code is under the MIT licence (see `LICENSE`). The packages that it uses are not part of this
repository and have their own licences. One of them, VARToolbox.jl, which the impulse responses of
the vector autoregressions use, is under the GNU General Public License v3.0. The data have their
own terms. DSGE.jl and the three packages that `dsge/` installs with it are under the BSD 3-Clause
licence.
