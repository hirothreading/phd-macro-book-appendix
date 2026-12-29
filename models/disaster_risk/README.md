# Business cycles with a time-varying risk of disaster

"Interest Rates and Asset Prices", section "Disaster risk and business cycles". A real business cycle model with Epstein-Zin
preferences, in which a rare disaster destroys capital and lowers productivity for good, and in
which the probability of a disaster changes over time. The section follows the January 2010
working-paper draft of Gourio (2012), not the published article, whose model is richer.

## Equations

With $k = K/z$, $c = C/z$ and $i = I/z$, the planner solves

$$v(k,p)^{1-\rho} = \max_{i \geq 0,\, N}\; \left(c^{\upsilon}(1-N)^{1-\upsilon}\right)^{1-\rho}
+ \beta\left(\mathrm{E}\left[\left(\tfrac{z'}{z}\right)^{\upsilon(1-\sigma)}
v(k',p')^{1-\sigma}\right]\right)^{\frac{1-\rho}{1-\sigma}}$$

$$c = k^{\alpha}N^{1-\alpha} - i, \qquad
k' = \frac{(1-x'b_k)\left[(1-\delta)k+i\right]}{z'/z}, \qquad
\frac{z'}{z} = e^{\mu+\gamma\epsilon'}(1-x'b_{tfp})$$

$$\ln p' = \rho_p \ln p + (1-\rho_p)\,\text{constant} + \sigma_p\epsilon_p'$$

where $x' = 1$ with probability $p$. The $g(k,p)$ of the chapter is $v^{1-\rho}$. There are no
adjustment costs: $\phi(i/k) = i/k$. The stochastic discount factor and the asset prices are
those of the chapter.

## Calibration

Table 1 of the draft, for a quarterly model.

| Parameter | In the code | Value | |
| --- | --- | --- | --- |
| $\alpha$, $\delta$ | `α`, `δ` | 0.34, 0.02 | Capital share, depreciation rate |
| $\upsilon$, $\beta$ | `υ`, `β` | 0.3, 0.993 | Share of consumption in utility, discount factor |
| $1/\rho$, $\sigma$ | `1/ρ`, `σ` | 2, 6 | Intertemporal elasticity, risk aversion |
| $\mu$, $\gamma$ | `μ`, `γ` | 0.0025, 0.01 | Growth of TFP, standard deviation of the normal shock |
| $b_k$, $b_{tfp}$ | `b_k`, `b_tfp` | 0.43, 0.43 | Size of a disaster |
| | `p̄` | 0.00425 | Average probability of a disaster |
| $\rho_p$ | `ρ_p` | 0.96 | Persistence of $\ln p$ |
| $\sigma_p/\sqrt{1-\rho_p^2}$ | `sd_p` | 1.5 | Unconditional standard deviation of $\ln p$ |
| $\lambda$ | `λ` | 2.5 | Leverage |
| $q(1-r)$ | `bond_loss` | 0.172 | Expected loss of government bonds in a disaster |

The draft leaves three choices open:

- **Average probability.** 0.425 percent is the average of $p$, as the text of the draft says, and
  not $e$ to the average of $\ln p$. With this reading the average returns on the risk-free bond,
  the government bond and equity are 0.24, 0.52 and 0.95 percent a quarter, as in its Table 3.
- **Loss of bonds.** Table 1 has a recovery rate of 0.828, which is a default probability of
  $q = 0.4$ and a recovery of $r = 0.57$. The text has $q = 0.6$, which does not give the returns in Table 3.
- **Leverage.** Table 1 has $\lambda = 2.5$ and the text has 3. This changes only the levered claim: with 3,
  its return is 2.18 instead of 2.07 percent a quarter before the shock, and -14.8 instead of
  -13.3 percent when the probability doubles.

## Solution

Value function iteration on a grid for $\ln k$ (260 points in the benchmark), with cubic splines between them. $p$ is a
Markov chain with nine states (Rouwenhorst's method, as in the draft), and the normal shock has five
Gauss-Hermite nodes. Investment is not restricted to a grid: it solves its first-order condition,
or it is zero. Each solution takes a few seconds.

| Check | Largest error |
| --- | --- |
| Euler equation between the points of the grid | 1e-4, close to where investment becomes zero; 1e-5 elsewhere |
| Price of equity against the capital stock, when investment is positive | 2e-6 |
| The same if disasters destroy only capital | 1e-6 |
| The same if disasters destroy only TFP, when repeated disasters push $k$ to the end of a long grid | 2e-3 |
| Proposition 1 (hours) and Proposition 2 (value function) of the chapter | 5e-7, 5e-10 |

The errors are relative, for capital between 0.4 and 2.5 times the steady state.

**The Markov chain matters.** The more states it has, the higher its highest probability. The
response of investment on impact, when the probability doubles, depends on this:

| States | 5 | 7 | 9 | 10 | 11 | 13 |
| --- | --- | --- | --- | --- | --- | --- |
| Highest probability (percent) | 3 | 6 | 10 | 13 | 17 | 26 |
| Investment (percent) | -5.6 | -4.1 | -3.9 | -2.8 | -0.6 | +3.9 |

The size also depends on the method. With Tauchen's method and 25 states between the same lowest and
highest values as the nine states, investment falls by 5.1 percent; with 29 states between those of
13 states, by 1.4 percent. The recession is weaker, and may vanish, when very high
probabilities are possible.

## Output

The shock comes in period 0. Before it, the economy has come to rest with $p$ at its average and no
shocks. A return of period $t$ is earned between $t-1$ and $t$.

| Script | Shows |
| --- | --- |
| `gourio_tfp_shock_irfs.jl` | A rise in $z$ of 1 percent: without disasters, with constant and with time-varying $p$ |
| `gourio_disaster_irfs.jl` | A disaster that destroys capital and TFP, only capital, or only TFP |
| `gourio_disaster_probability_quantities.jl` | A doubling of $p$: quantities |
| `gourio_disaster_probability_returns.jl` | A doubling of $p$: returns |

After it doubles, $p$ follows the path that households expect. Because $\ln p$ is persistent and
its distribution is skewed, the expected $p$ stays near twice its average for ten quarters and then falls.

`model.jl` has the model, `spline.jl` the cubic splines and `plots.jl` the look of the figures.

## Differences from the draft

- The draft's Figures 1 and 2 (disasters, TFP shock) do not seem to use its Table 1. In the model
  without disasters, $\beta = 0.99$ gives the quantities and the returns on bonds and equity of its
  Figure 2: investment rises by 2.60 percent, and the returns are 1.22 percent a quarter. With
  Table 1 the numbers are 2.37 and 0.91. Our figures use Table 1 throughout.
- In the draft, investment is zero for eight quarters after a disaster that destroys only TFP. With
  the parameters of Table 1 it falls by 97 percent and recovers at once.
- The levered claim is riskier here. After a doubling of $p$ it loses 13 percent, against 8 in the
  draft. We price it with the formulas of the chapter, and could not find what the draft does
  differently.
