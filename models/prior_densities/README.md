# Prior densities

"The New Keynesian DSGE Model", section "Bayesian methods for DSGE". The densities of three families of priors:

| Family | Support | Density | Mean |
| --- | --- | --- | --- |
| Normal | all real numbers | $\frac{1}{\sqrt{2\pi\sigma^2}}e^{-(x-\mu)^2/(2\sigma^2)}$ | $\mu$ |
| Gamma | $x > 0$ | $\frac{x^{k-1}e^{-x/\theta}}{\Gamma(k)\theta^k}$ | $k\theta$ |
| Beta | $0 < x < 1$ | $\frac{\Gamma(\alpha+\beta)}{\Gamma(\alpha)\Gamma(\beta)}x^{\alpha-1}(1-x)^{\beta-1}$ | $\frac{\alpha}{\alpha+\beta}$ |

Dynare asks for the mean and the standard deviation of a prior, not for $k$ and $\theta$ or
$\alpha$ and $\beta$.

## Output

`prior_densities` plots four or five members of each family. The parameters are examples that
show the shapes that a family can take. They do not come from an estimated model.
