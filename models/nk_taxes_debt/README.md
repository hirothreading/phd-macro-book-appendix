# Optimal policy with distortionary taxes and government debt

"Optimal Monetary Policy in the New Keynesian Model", section "Optimal policy when the steady-state distortion is large". The model is the one of
Ferrero, A. (2012), "The Advantage of Flexible Targeting Rules", *Journal of Money, Credit and Banking* 44(5), and of
Benigno, P. and M. Woodford (2003), "Optimal Monetary and Fiscal Policy: A Linear-Quadratic Approach", *NBER Macroeconomics Annual* 18.
The policymaker minimises $\frac{1}{2}\mathrm{E}_0\sum_t\beta^t(\pi_t^2 + \vartheta x_t^2)$ subject to the Phillips curve and the government's
budget constraint,

$$\pi_t = \beta\mathrm{E}_t\pi_{t+1} + \kappa(x_t + \psi\tilde\tau_t), \quad
\mathcal{B}_t = (1-\beta)(b_y x_t + b_\tau\tilde\tau_t) + \beta\mathrm{E}_t\mathcal{B}_{t+1}, \quad
\mathcal{B}_t = \hat b_{t-1} - \pi_t - \sigma x_t + f_t,$$

where $x_t$ is the output gap, $\tilde\tau_t$ the tax gap, $\hat b_t$ the real value of debt at maturity and $f_t$ the fiscal stress.
The first-order conditions make the multiplier on the budget constraint a random walk, and expected inflation is zero.

## Parameters

The calibration of the paper: $\beta = 0.99$, $\sigma = 0.157$, $\omega = 0.473$, $\kappa = 0.0236$, $\epsilon = 10$, a tax rate of 20 percent
and debt of 60 percent of annual output. The weight is $\vartheta = \kappa/\epsilon$, to which the formula of the paper reduces when the
steady-state budget has no lump-sum transfers. A period is a quarter.

## Output

`nk_optimal_taxes_debt`: a one-off fiscal stress of 10 percent of the debt (6 percent of annual output).

| | Period 0 | From period 1 on |
| --- | --- | --- |
| Output gap, percent | 0.15 | -0.69 |
| Inflation, percent per quarter | 0.13 | 0 |
| Tax rate, percentage points | 2.60 | 0.35 |
| Debt, percent | 8.73 | 8.73 |
