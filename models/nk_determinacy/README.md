# Determinacy in the New Keynesian model

"Determinacy in the New Keynesian Model", section "Determinacy in a simple New Keynesian model". The model has the dynamic IS
equation, the New Keynesian Phillips curve and a Taylor-type rule:

$$\tilde y_t = \mathrm{E}_t\tilde y_{t+1} - \sigma^{-1}(\hat i_t - \mathrm{E}_t\pi_{t+1} - \hat r_t^f),
\quad \pi_t = \beta \mathrm{E}_t\pi_{t+1} + \kappa\tilde y_t + u_t,
\quad \hat i_t = \hat r_t^f + \phi_\pi\pi_t + \phi_y\tilde y_t.$$

For non-negative $\phi_\pi$ and $\phi_y$, the equilibrium is unique if and only if

$$\phi_\pi + \frac{(1-\beta)\phi_y}{\kappa} > 1.$$

## Parameters

$\beta = 0.99$, $\sigma = \varphi = 1$ and $\phi = 0.75$, as in "The New Keynesian DSGE Model". The slope of the
Phillips curve is then $\kappa = \frac{(1-\phi)(1-\phi\beta)}{\phi}(\sigma+\varphi) = 0.172$. The
calibration of Galí (2015) has other values of $\varphi$ and of the labour share, but gives the
same $\kappa$. A period is a quarter and interest rates are quarterly, so a coefficient on the
output gap in a rule for the annual interest rate has to be divided by 4.

## Output

`nk_determinacy_region` shades the values of $\phi_y$ and $\phi_\pi$ for which there are
infinitely many stable equilibria. The boundary falls from $\phi_\pi = 1$ at $\phi_y = 0$ to 0.88
at $\phi_y = 2$. The tests compare it with the eigenvalues of the model on a grid.
