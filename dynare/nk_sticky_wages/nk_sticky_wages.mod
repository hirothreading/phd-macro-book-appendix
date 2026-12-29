// The New Keynesian model with sticky prices and sticky wages, log-linearised.
//
// One file for all cases. The macro variables STICKY_PRICES and STICKY_WAGES (1 or 0) choose the
// rigidities, and POLICY chooses monetary policy:
//     POLICY=0      interest rate rule
//     POLICY=1      price inflation is zero in every period
//     POLICY=2      wage inflation is zero in every period
//     POLICY=3      the output gap is zero in every period
// For example: dynare nk_sticky_wages -DSTICKY_WAGES=0
//
// Every variable is a deviation from steady state in percent. Rates are quarterly, in percentage
// points.

@#ifndef STICKY_PRICES
    @#define STICKY_PRICES = 1
@#endif
@#ifndef STICKY_WAGES
    @#define STICKY_WAGES = 1
@#endif
@#ifndef POLICY
    @#define POLICY = 0
@#endif

// DECLARE VARIABLES
var
y           $\hat{y}$               (long_name='Output')
n           $\hat{n}$               (long_name='Hours worked')
mc          ${\widehat{mc}}$        (long_name='Real marginal cost')
i           $\hat{i}$               (long_name='Nominal interest rate')
mrs         ${\widehat{mrs}}$       (long_name='Marginal rate of substitution')
mu_w        ${\hat{\mu}^{w}}$       (long_name='Wage markup')
w           $\hat{w}$               (long_name='Real wage')
a           $\hat{a}$               (long_name='Technology')
pi          $\hat{\pi}$             (long_name='Price inflation')
pi_w        ${\hat{\pi}^{w}}$       (long_name='Wage inflation')
mu_p        ${\hat{\mu}^{p}}$       (long_name='Price markup')
y_gap       $\tilde{y}$             (long_name='Output gap')
r           $\hat{r}$               (long_name='Real interest rate')
;

// EXOGENOUS SHOCKS
varexo
eps_a       ${\epsilon_{a}}$        (long_name='Technology shock')
@#if POLICY == 0
eps_i       ${\epsilon_{i}}$        (long_name='Interest rate shock')
@#endif
;

// PARAMETERS
parameters
epsilon_p   ${\epsilon_{p}}$        (long_name='Elasticity of substitution between goods')
epsilon_w   ${\epsilon_{w}}$        (long_name='Elasticity of substitution between types of labour')
phi_p       ${\phi_{p}}$            (long_name='Calvo parameter for prices')
phi_w       ${\phi_{w}}$            (long_name='Calvo parameter for wages')
betta       $\beta$                 (long_name='Discount factor')
sigma       $\sigma$                (long_name='Relative risk aversion')
varphi      $\varphi$               (long_name='Inverse Frisch elasticity')
rho_a       ${\rho_{a}}$            (long_name='Persistence of technology')
rho_i       ${\rho_{i}}$            (long_name='Interest rate smoothing')
phi_pi      ${\phi_{\pi}}$          (long_name='Response of the interest rate to inflation')
lambda_p    ${\lambda_{p}}$         (long_name='Slope of the price Phillips curve')
lambda_w    ${\lambda_{w}}$         (long_name='Slope of the wage Phillips curve')
;

// PARAMETERISE
epsilon_p = 10;
epsilon_w = 10;
phi_p     = 0.75;
phi_w     = 0.75;
betta     = 0.99;
sigma     = 1;
varphi    = 1;
rho_a     = 0.95;
rho_i     = 0.8;
phi_pi    = 1.5;
lambda_p  = (1-phi_p)*(1-phi_p*betta)/phi_p;
lambda_w  = (1-phi_w)*(1-phi_w*betta)/(phi_w*(1+epsilon_w*varphi));

// DECLARE MODEL
model(linear);
[name='Dynamic IS equation']
y = y(+1) - 1/sigma*(i - pi(+1));

[name='Real marginal cost']
mc = w - a;

[name='Production function']
y = a + n;

@#if STICKY_PRICES
[name='Price Phillips curve']
pi = lambda_p*mc + betta*pi(+1);
@#else
[name='Flexible prices: real marginal cost is constant']
mc = 0;
@#endif

@#if STICKY_WAGES
[name='Wage Phillips curve']
pi_w = -lambda_w*mu_w + betta*pi_w(+1);
@#else
[name='Flexible wages: the wage markup is constant']
mu_w = 0;
@#endif

[name='Wage markup']
mu_w = w - mrs;

[name='Marginal rate of substitution']
mrs = varphi*n + sigma*y;

[name='Wage inflation']
pi_w = w - w(-1) + pi;

@#if POLICY == 0
[name='Interest rate rule']
i = rho_i*i(-1) + (1-rho_i)*phi_pi*pi + eps_i;
@#elseif POLICY == 1
[name='Price inflation targeting']
pi = 0;
@#elseif POLICY == 2
[name='Wage inflation targeting']
pi_w = 0;
@#else
[name='Output gap targeting']
y_gap = 0;
@#endif

[name='Technology']
a = rho_a*a(-1) + eps_a;

// Definitions
[name='Price markup']
mu_p = -mc;

[name='Output gap']
y_gap = y - (1+varphi)/(sigma+varphi)*a;

[name='Real interest rate']
r = i - pi(+1);
end;

steady;
check;

// DECLARE SHOCKS
shocks;
var eps_a; stderr 1;
@#if POLICY == 0
var eps_i; stderr 0.25;
@#endif
end;

// SOLVE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=21,nograph);
