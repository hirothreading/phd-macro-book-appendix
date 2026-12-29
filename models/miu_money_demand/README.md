# Money demand and the welfare cost of inflation

"Building a Monetary DSGE Model", section "The demand for money" and "The welfare cost of inflation". Households have utility
from consumption $c$ and real money balances $m$,

$$u(c,m) = \left[a c^{1-b} + (1-a) m^{1-b}\right]^{\frac{1}{1-b}}.$$

They hold money until the marginal rate of substitution equals its opportunity cost,
$u_m/u_c = i/(1+i)$, which gives the money demand curve:

$$m(i) = \left(\frac{1-a}{a}\right)^{1/b}\left(\frac{i}{1+i}\right)^{-1/b} c.$$

## Parameters

$a = 0.9$ and $b = 2.56$, as in the chapter, which takes $b$ from Chari, Kehoe and McGrattan
(2000). Consumption is 1. The nominal interest rate $i^* = 40$ percent is our choice, to make
the areas easy to see.

## Output

`miu_welfare_cost_of_inflation` plots the money demand curve and the consumer surplus lost at
$i^*$. The part to the left of $m(i^*) = 0.69$ is revenue from the inflation tax, a transfer. The
part to the right is the deadweight loss. It goes on beyond the right edge of the figure
(with about 30 percent of its area), because money demand is infinite at an interest rate of zero.

The figure follows one in Walsh (2010), which shades the two parts in the same colour and
starts the horizontal axis at 0.5.
