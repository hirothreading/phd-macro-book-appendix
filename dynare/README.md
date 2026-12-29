# Dynare models

One folder per model. Each has the `.mod` file, a MATLAB script `run_<name>.m` that solves the
model with Dynare and writes CSV files to `results/`, and the Julia scripts that turn these
files into figures and tables. MATLAB draws nothing. A model that is also in `../models/` has no
Julia scripts here: its figures come from the Julia solution, and a test compares the two.
The exception is `nk_elb_occbin/`: its figures are drawn here from Dynare's files, and the Julia
solution of the same paths, in `../models/elb_piecewise_linear/`, is there to be read and to test
them against.
The linear models are also solved with DSGE.jl, in [`../dsge/`](../dsge/README.md) under the same
folder names.

| Folder | Model | Chapter |
| --- | --- | --- |
| [`rbc_baseline/`](rbc_baseline/README.md) | Baseline real business cycle model | 6 |
| [`rbc_log_leisure/`](rbc_log_leisure/README.md) | Real business cycle model with log utility in consumption and leisure | 6 |
| [`rbc_habits/`](rbc_habits/README.md) | RBC model with external habits and investment adjustment costs | 9 |
| [`rbc_investment_shocks/`](rbc_investment_shocks/README.md) | RBC model with neutral and investment-specific technology shocks | 9 |
| [`smets_wouters_2007/`](smets_wouters_2007/README.md) | Estimated medium-scale New Keynesian model of Smets and Wouters (2007) | 11 |
| [`iacoviello_full/`](iacoviello_full/README.md) | Extended model of Iacoviello (2005): housing collateral, two types of household, entrepreneurs | 17 |
| [`defk_liquidity/`](defk_liquidity/README.md) | Liquidity shocks, the zero lower bound and asset purchases, following Del Negro, Eggertsson, Ferrero and Kiyotaki (2017) | 18 |
| [`nk_calvo/`](nk_calvo/README.md) | New Keynesian model with Calvo pricing, under a money growth rule and a Taylor rule | 11 |
| [`nk_optimal_policy/`](nk_optimal_policy/README.md) | Optimal policy after a cost-push shock, under discretion and commitment | 13 |
| [`nk_elb_occbin/`](nk_elb_occbin/README.md) | New Keynesian model with a lower bound on the interest rate, after a small and a large fall in the efficient real rate, solved with OccBin | 14 |
| [`nk_sticky_wages/`](nk_sticky_wages/README.md) | New Keynesian model with sticky prices and wages; welfare losses under four policies | 15 |
| [`bgg_accelerator/`](bgg_accelerator/README.md) | The financial accelerator of Bernanke, Gertler and Gilchrist (1999), with and without the accelerator | 17 |
| [`growth_deterministic/`](growth_deterministic/README.md) | Deterministic growth model: the linearised saddle path | 7 |
| [`growth_stochastic/`](growth_stochastic/README.md) | Stochastic growth model | 7 |
| [`kiyotaki_moore/`](kiyotaki_moore/README.md) | Simple credit cycles model of Kiyotaki and Moore (1997) | 17 |
| [`iacoviello_basic/`](iacoviello_basic/README.md) | Basic model of Iacoviello (2005): housing collateral, patient households and entrepreneurs | 17 |

The CSV files are part of the repository, so the figures and tables can be built without
MATLAB. From the folder of `build.jl`:

```bash
julia --project=. build.jl ch06
```

## Solve a model again

This needs [Dynare](https://www.dynare.org/download/) and MATLAB. The files in `results/` were
written with Dynare 7.2 and MATLAB R2026a. Add Dynare's `matlab` folder to the MATLAB path
(`addpath`), change to the model's folder, and run its script:

```matlab
run_rbc_baseline
```

or, from a terminal in the model's folder,

```bash
matlab -batch "addpath('<Dynare folder>/matlab'); run_rbc_baseline"
```

Dynare writes its own files beside the `.mod` file: the folders `+<name>/` and `<name>/`, and
`<name>.log`. They can be deleted.
