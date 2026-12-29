# Monetary policy at the effective lower bound in two periods

"The Effective Lower Bound", section "Optimal policy in a two-period model". The efficient real rate is
negative in period 1 and back at its steady state in period 2, and the interest rate cannot be negative:

$$x_1 = x_2 - \sigma^{-1}(i_1-\pi_2-r_1), \quad \pi_1 = \kappa x_1+\beta\pi_2, \quad
x_2 = -\sigma^{-1}(i_2-\rho), \quad \pi_2 = \kappa x_2, \quad i_1, i_2\geq 0.$$

From period 3 on the economy is in the steady state with zero inflation. The loss is
$\frac{1}{2}[\pi_1^2+\vartheta x_1^2+\beta(\pi_2^2+\vartheta x_2^2)]$.

## Method

**Optimal policy** has a closed form. Under discretion $i_1=\max\{0,r_1\}$ and $i_2=\rho$. Under commitment
and with $r_1<0$, $i_1=0$ and $i_2=\max\{0,\rho+\eta_r r_1\}$, where $\eta_r$ (`promise_effects`) depends on
$\beta$, $\sigma$, $\kappa$ and $\vartheta$ only. `multipliers` gives the multipliers of the constraints.

**Interest rate rules** set $i_t=\max\{0,n_t\}$. The notional rate $n_t$ is

| Rule | Notional rate |
| --- | --- |
| Taylor | $r_t+\phi_\pi\pi_t$ |
| Price-level targeting | $r_t+\phi_{pl}(p_t-p^*)$, with $p_0=p^*$ |
| Inertia, actual rate | $(1-\rho_i)(r_t+\phi_\pi\pi_t)+\rho_i i_{t-1}$, with $i_0=\rho$ |
| Inertia, notional rate | $(1-\rho_i)(r_t+\phi_\pi\pi_t)+\rho_i n_{t-1}$, with $n_0=\rho$ |
| Reifschneider and Williams (2000) | $r_t+\phi_\pi\pi_t-\alpha_z Z_t$, with $Z_1=0$ and $Z_t$ the sum of the past deviations $i_s-(r_s+\phi_\pi\pi_s)$, $s<t$ |

Given whether the bound binds in each period, the model is linear. `rule_equilibria` solves all four
combinations and keeps the consistent ones, so it would find several equilibria if there were any;
`rule_determinants` gives the determinants of the four systems, which have the same sign if and only if there
is exactly one equilibrium for every intercept of the rule.

## Parameters

$\beta=0.99$, $\sigma=1$, $\rho=-\ln\beta$. The slope $\kappa=0.172$ and the weight $\vartheta=0.019$ come from
[`../nk_optimal_policy/`](../nk_optimal_policy/README.md). The rules have $\phi_\pi=\phi_{pl}=1.5$ and
$\rho_i=\alpha_z=0.5$ unless the output says otherwise. A period is a quarter. The efficient rate in period 1 is
-4 percent per year in the first two figures and -6 in the comparison of rules: at -4 percent the
inertial rules only just reach zero, and the two of them cannot be told apart.

## Output

| ID | Content |
| --- | --- |
| `elb_two_period_discretion_commitment` | Paths and losses under discretion and commitment |
| `elb_two_period_tradeoff` | The loss, and the marginal cost and benefit of a lower $i_2$, as functions of $i_2$ |
| `elb_two_period_rules` | Paths under the five rules and commitment, and each rule's place on the loss curve |
| `elb_two_period_rules_table` | Outcomes and losses under optimal policy and under each rule |

Under commitment the loss is 28 percent of the loss under discretion, for every shock for which the
bound binds in period 1 only. The Taylor rule gives the outcome of discretion. The
Reifschneider-Williams rule gives the outcome of commitment at $\alpha_z=0.495$, whatever the size of such
a shock (`commitment_coefficient`). The order of the rules depends on their coefficients.

```bash
julia --project=. build.jl elb_two_period_rules
```
