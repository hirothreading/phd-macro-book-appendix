# The Calvo model with steady-state inflation

"The New Keynesian DSGE Model", section "The steady state". Each quarter a firm can change its price with probability
$1-\phi$. In a steady state with inflation $\bar\pi$, reset price inflation, price dispersion and
real marginal cost are

$$1+\bar\pi^{\#} = \left(\frac{(1+\bar\pi)^{1-\epsilon}-\phi}{1-\phi}\right)^{\frac{1}{1-\epsilon}},
\quad \bar v^p = \frac{(1-\phi)(1+\bar\pi)^{\epsilon}(1+\bar\pi^{\#})^{-\epsilon}}{1-\phi(1+\bar\pi)^{\epsilon}},
\quad \overline{mc} = \frac{1+\bar\pi^{\#}}{1+\bar\pi}\,\frac{\epsilon-1}{\epsilon}\,
\frac{1-\phi\beta(1+\bar\pi)^{\epsilon}}{1-\phi\beta(1+\bar\pi)^{\epsilon-1}}.$$

The price markup is $1/\overline{mc}$.

## Parameters

$\epsilon = 10$, $\phi = 0.75$ and $\beta = 0.99$, as in the chapter, which takes them from Sims
(2017). Inflation is per quarter. With these values the steady state exists for inflation below
2.9 percent per quarter.

## Output

- `nk_trend_inflation_price_dispersion`: reset price inflation and price dispersion. At
  inflation of 2 percent per quarter they are 12.5 percent and 1.096.
- `nk_trend_inflation_marginal_cost`: real marginal cost and the markup. At inflation of 2
  percent per quarter they are 0.836 and 1.196, against 0.9 and 1.111 under flexible prices.

Marginal cost is slightly above its flexible-price value for inflation between 0 and 0.2
percent per quarter, too little to see in the figure.
