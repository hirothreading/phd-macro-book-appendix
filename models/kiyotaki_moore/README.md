# Credit cycles: the simple model of Kiyotaki and Moore (1997)

"Financial Frictions", section "Credit cycles (Kiyotaki and Moore, 1997)". Farmers borrow from more patient
gatherers against the value of their land. The section follows Eric Sims's lecture notes (2020).

## Equations

With a productivity shock $\epsilon_t$ that lasts for one period, and with both constraints
binding, the eight equilibrium conditions of the chapter are

$$1+\varphi_t = \frac{\beta(1+\varphi_{t+1})+\mu_t}{\beta'}, \qquad
q_t(1+\varphi_t)+\beta c\varphi_{t+1} = \beta(1+\varphi_{t+1})(a+c+q_{t+1})+\mu_t q_{t+1}$$

$$q_t(k_t-k_{t-1})+\frac{b_{t-1}}{\beta'}+x_t = (1+\epsilon_t)(a+c)k_{t-1}+b_t, \qquad
b_t = \beta' q_{t+1}k_t, \qquad x_t = (1+\epsilon_t)ck_{t-1}$$

$$q_t = \beta'\left[G'(k'_t)+q_{t+1}\right], \qquad k_t+mk'_t = \bar{K}, \qquad
x_t+mx'_t = Y_t = (1+\epsilon_t)\left[(a+c)k_{t-1}+mG(k'_{t-1})\right]$$

with $G(k') = (z+k')^\alpha$. Land $k_t$ is chosen in period $t$ and produces in $t+1$.

## Calibration

The values of the chapter.

| Parameter | In the code | Value | |
| --- | --- | --- | --- |
| $\beta$, $\beta'$ | `β`, `β′` | 0.98, 0.99 | Discount factors of farmers and gatherers |
| $m$ | `m` | 0.5 | Gatherers per farmer |
| $\bar{K}$ | `K` | 1 | Supply of land |
| $a$, $c$ | `a`, `c` | 0.7, 0.3 | Tradable and non-tradable output of farmers per unit of land |
| $z$, $\alpha$ | `z`, `α` | 0.01, 1/3 | Technology of gatherers |
| $\epsilon_0$ | `PRODUCTIVITY_SHOCK` | 0.0001 percent | Productivity shock |

In the steady state farmers hold $k = 0.84$ of the land. The efficient allocation gives them
$k^e = 0.91$. The multipliers are $\mu = 0.21$ and $\varphi = 20$.

## Solution

Two substitutions reduce the linearised model to one state variable. The gatherers' condition
makes $u_t = q_t-\beta'q_{t+1} = \beta'G'(k'_t)$ the user cost of land. With both constraints
binding, the farmers' budget constraint then says that they spend their net worth on it:

$$u_t k_t = (1+\epsilon_t)ak_{t-1} + q_tk_{t-1} - \frac{b_{t-1}}{\beta'}.$$

`solve_linear_re` solves this system for $q_t$, $\varphi_t$ and $k_t$. The other variables
follow from the conditions above.

A Dynare version of the model, from the nonlinear equations, is in
[`../../dynare/kiyotaki_moore/`](../../dynare/kiyotaki_moore/README.md).

## Size of the shock

Farmers owe 99 percent of the value of their land, so a small rise in its price multiplies
their net worth. On impact their land rises by 78 times the shock in percent, and output rises
by 16 times the shock one period later. Large shocks are therefore outside the range where the
linear solution makes sense:

- From 0.0037 percent, the linear solution has $\mu_0 < 0$, although it assumes that the
  borrowing constraint binds.
- Without linearising, land rises by less. The linear response of land on impact is 2 percent
  larger than the exact one for a shock of 0.0001 percent, and a third larger for 0.002 percent.

The linear responses are proportional to the shock, so their shape does not depend on its size.

## Output

`kiyotaki_moore_productivity_irfs`: responses of $k$, $k'$, $Y$, $q$ and $\mu$, in percent
deviations from the steady state.

## Differences from Sims (2020)

- The shock also multiplies non-tradable output in the consumption constraint, so that farmers
  cannot buy land with it. This agrees with equation (14a) of the paper. It makes the responses of
  $k$, $k'$, $q$ and $\mu$ smaller by the factor $a/(a+c) = 0.7$.
- Land is dated as in the equations: $k_t$ and $k'_t$ respond in the period of the shock.
- The shock is much smaller, for the reason above.
