# The linear models, solved with DSGE.jl

The linear models of the book, solved a second time in Julia with `gensys`, the solver of the
Federal Reserve Bank of New York's [DSGE.jl](https://github.com/FRBNY-DSGE/DSGE.jl). Each model
has a folder with the same name as its Dynare version in [`../dynare/`](../dynare/README.md),
so that the two can be read side by side.

Nothing here is needed to build the figures and tables of the book. The results are saved in
each model's `results/` folder, and the tests in `../test/` compare them with the results of
Dynare and with the Julia solutions in `../models/` without loading DSGE.jl.

## Models

| Folder | Model | Chapter |
| --- | --- | --- |
| `rbc_baseline/` | Baseline real business cycle model: impulse responses and two simulations | 6 |
| `rbc_log_leisure/` | Real business cycle model with log utility in consumption and leisure: moments of the HP-filtered variables | 6 |
| `growth_deterministic/` | Deterministic growth model: the linearised saddle path | 7 |
| `growth_stochastic/` | Stochastic growth model | 7 |
| `rbc_habits/` | RBC model with external habits and investment adjustment costs | 9 |
| `rbc_investment_shocks/` | RBC model with neutral and investment-specific technology shocks | 9 |
| `nk_calvo/` | New Keynesian model with Calvo pricing, under a money growth rule and a Taylor rule | 11 |
| `nk_determinacy/` | Three-equation New Keynesian model: for which Taylor rules the solution exists and is unique | 12 |
| `nk_optimal_policy/` | Optimal policy after a cost-push shock, under discretion and commitment, from the first-order conditions | 13 |
| `nk_sticky_wages/` | New Keynesian model with sticky prices and wages; welfare losses under four policies | 15 |
| `bgg_accelerator/` | The financial accelerator of Bernanke, Gertler and Gilchrist (1999), with and without the accelerator | 17 |
| `kiyotaki_moore/` | Simple credit cycles model of Kiyotaki and Moore (1997) | 17 |
| `iacoviello_basic/` | Basic model of Iacoviello (2005) | 17 |
| `iacoviello_full/` | Extended model of Iacoviello (2005) | 17 |

Every model is written in its linear form. Where the Dynare file states a model in levels and
lets Dynare linearise it, the file here has the equations linearised by hand, so the agreement
of the two also checks the linearisation. The results have the file names, columns and units of
the Dynare results. `nk_determinacy/` has no Dynare version: its file says, for a grid of rule
coefficients, whether a stable solution exists and whether it is unique.

## Set up

This folder has its own list of packages, because DSGE.jl is large and its registered release
(1.3.0, November 2021) does not install on current versions of Julia. `Project.toml` takes DSGE.jl and three
packages it needs (ModelConstructors.jl, SMC.jl and StateSpaceRoutines.jl) from the commits
of their GitHub repositories that do, and `Manifest.toml` records every version. From this folder:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

On a new installation of Julia this took about 10 minutes and 7.6 GB of disk space when we tried
it (an Apple M4, December 2026); the main environment of this repository takes about 3 minutes
and under 1 GB.

DSGE.jl prints three warnings about unused type variables when it loads. They do not affect
the results.

## Run

```bash
julia --project=. run.jl                 # solve every model and write its results
julia --project=. run.jl rbc_baseline    # one model
julia --project=. run.jl --check         # solve, and compare with the saved results
```

To work with a model interactively, start `julia --project=.` in this folder and run:

```julia
include("rbc_baseline/model.jl")
solution = solve(rbc_model())
impulse_responses(solution, :EPS_A)
```

## How a model is written

`gensys` solves models of the form of Sims (2002),

    Γ₀ xₜ = Γ₁ xₜ₋₁ + Ψ εₜ + Π ηₜ,

where x holds the variables, ε the shocks and η the expectational errors. An expectation is
a variable of its own: if `EC` stands for EₜCₜ₊₁, the model has the equation
Cₜ = ECₜ₋₁ + ηₜ, in which ηₜ is the error made in forecasting Cₜ one period earlier. The
solution is xₜ = G xₜ₋₁ + H εₜ.

[`gensys_model.jl`](gensys_model.jl) lets a model file state one equation per line. This is the
baseline real business cycle model:

```julia
model = GensysModel([:Y, :C, :N, :I, :K, :R, :A, :EC, :ER]; shocks = [:EPS_A])
(; Y, C, N, I, K, R, A, EC, ER) = variables(model)

equation!(model, Y - (1 - s) * C - s * I)                        # resource constraint
equation!(model, Y - A - (1 - α) * N; lagged = α * K)            # production
equation!(model, K - δ * I; lagged = (1 - δ) * K)                # capital
equation!(model, R - (1 - β * (1 - δ)) * Y; lagged = -(1 - β * (1 - δ)) * K)   # return on capital
equation!(model, C - EC + ER / σ)                                # Euler equation
equation!(model, N - Y + σ * C)                                  # labour supply
equation!(model, A; lagged = ρ * A, shock = :EPS_A => sd)        # technology
expectation!(model, EC, C)                                       # EC is EₜCₜ₊₁
expectation!(model, ER, R)                                       # ER is EₜRₜ₊₁
```

Each name is a vector that picks its variable. The first argument of `equation!` is the row of
Γ₀, the variables of period t, and `lagged` is the row of Γ₁, the variables of period t-1.
So the production function Yₜ = Aₜ + αKₜ₋₁ + (1-α)Nₜ is written with Y - A - (1-α)N on
the left and αK under `lagged`. `solve` stops with an error unless `gensys` reports exactly one
stable solution.

The other functions are `impulse_responses`, `simulate`, `covariance` (the unconditional
covariance matrix of the variables) and `existence_uniqueness`. `gensys` counts a root on the
unit circle as stable, so a model may contain a price level or a permanent shock.

## What stays in Dynare

The estimation of the model of Smets and Wouters (2007) and the model of Del Negro, Eggertsson,
Ferrero and Kiyotaki (2017), which has an occasionally binding lower bound on the interest
rate, are solved only in Dynare.

## Licence

DSGE.jl, ModelConstructors.jl, SMC.jl and StateSpaceRoutines.jl are under the BSD 3-Clause
licence. They are not part of this repository.
