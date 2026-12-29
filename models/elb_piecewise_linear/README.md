# The piecewise-linear method for a lower bound on the interest rate

"The Effective Lower Bound", section on solving models with an occasionally binding constraint. The
algorithm of Guerrieri and Iacoviello (2015), written out for the three-equation New Keynesian model
with $i_t=\max\{0,\rho+\phi_\pi\pi_t+\phi_y x_t\}$ and an efficient real rate that follows an AR(1) process with
persistence $\rho_e$. It gives the same paths as Dynare's OccBin in
[`../../dynare/nk_elb_occbin/`](../../dynare/nk_elb_occbin/README.md), which draws the book's figures.

## Method

There are two regimes: the bound is slack (the reference regime) or it binds (the alternative
regime). With rates in deviation from $\rho$ and $\boldsymbol{Y}_t=(x_t,\pi_t,i_t,r_t)'$, each is a linear system

$$\boldsymbol{A}\mathrm{E}_t\boldsymbol{Y}_{t+1}+\boldsymbol{B}\boldsymbol{Y}_t+\boldsymbol{C}\boldsymbol{Y}_{t-1}+\boldsymbol{D}+\boldsymbol{E}\epsilon_t=0,$$

and only the row of the interest rate differs. A shock arrives in the first period and is a
surprise. Everyone then expects no further shocks and a return to the reference regime.

1. Guess the periods in which the bound binds.
2. Solve backwards from the last period, after which the solution of the reference regime holds:
   $\boldsymbol{Y}_t=\boldsymbol{P}_t\boldsymbol{Y}_{t-1}+\boldsymbol{d}_t$. Then compute the path forwards.
3. Compare the path with the guess. The bound should bind where the notional rate is negative and
   nowhere else.
4. If a period is in the wrong regime, switch it and go back to step 2.

| Function | Result |
| --- | --- |
| `piecewise_linear_path(m, ϵ; ρ_e, periods, guess, maxit)` | The path with the bound, the periods in which it binds, and all guesses |
| `path_given_regimes(reference, alternative, binding, ϵ)` | Step 2 for a given guess |
| `linear_path(m, ϵ; ρ_e, periods)` | The path without the bound |

An error says so if the guesses repeat, if there are too many of them, or if the bound still binds in
the last period.

In this model the path that returns to the reference regime is unique. The model has no endogenous
state variable, so that, given the next period, the current one is a single equation in $x_t$ with an
increasing left-hand side. The method finds this path from every starting guess in the tests. This is
not so in every model.

## Parameters

`NewKeynesianModel` from [`../elb_coherency/`](../elb_coherency/README.md): $\beta=0.99$, $\sigma=1$,
$\kappa=0.172$, $\phi_\pi=1.5$ and $\phi_y=0$. The example has $\rho_e=0.8$. A period is a quarter.

```julia
include("models/elb_piecewise_linear/model.jl")
path = piecewise_linear_path(NewKeynesianModel(), -0.06 / 4; ρ_e = 0.8)
400 * path.π[1]        # -10.85 percent a year
```

`../../test/test_nk_elb_occbin.jl` compares the paths with Dynare's, with a solution that needs no
guess, and with the closed form of the linear model.
