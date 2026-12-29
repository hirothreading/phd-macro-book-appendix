// The New Keynesian model with Calvo pricing in its nonlinear form.
//
// One file for both monetary policy rules of the chapter. The macro variable TAYLOR_RULE
// chooses between them:
//     dynare nk_calvo -DTAYLOR_RULE=0      exogenous money growth
//     dynare nk_calvo -DTAYLOR_RULE=1      Taylor rule
// Real quantities are in levels. Interest and inflation rates are net and quarterly.

@#ifndef TAYLOR_RULE
    @#define TAYLOR_RULE = 0
@#endif

// DECLARE VARIABLES
var
C           $C$                 (long_name='Consumption')
Y           $Y$                 (long_name='Output')
N           $N$                 (long_name='Hours worked')
w           $w$                 (long_name='Real wage')
mc          $mc$                (long_name='Real marginal cost')
m           $m$                 (long_name='Real money balances')
R           $R$                 (long_name='Gross nominal interest rate')
i           $i$                 (long_name='Net nominal interest rate')
r           $r$                 (long_name='Net real interest rate')
pi          $\pi$               (long_name='Inflation')
pi_reset    ${\pi^{\#}}$        (long_name='Reset price inflation')
v_p         ${v^{p}}$           (long_name='Price dispersion')
x_1         ${x_{1}}$           (long_name='First auxiliary variable of the reset price')
x_2         ${x_{2}}$           (long_name='Second auxiliary variable of the reset price')
A           $A$                 (long_name='Productivity')
Y_f         ${Y^{f}}$           (long_name='Flexible-price output')
y_gap       ${\tilde{y}}$       (long_name='Output gap')
@#if !TAYLOR_RULE
dln_m       ${\Delta\ln m}$     (long_name='Growth of real money balances')
@#endif
;

// EXOGENOUS SHOCKS
varexo
eps_a       ${\epsilon_{a}}$    (long_name='Productivity shock')
@#if TAYLOR_RULE
eps_i       ${\epsilon_{i}}$    (long_name='Monetary policy shock')
@#else
eps_m       ${\epsilon_{m}}$    (long_name='Money supply shock')
@#endif
;

// PARAMETERS
parameters
betta       $\beta$             (long_name='Discount factor')
sigma       $\sigma$            (long_name='Relative risk aversion')
varphi      $\varphi$           (long_name='Inverse Frisch elasticity')
psii        $\psi$              (long_name='Weight on the disutility of labour')
theta       $\theta$            (long_name='Weight on real money balances')
epsilon     $\epsilon$          (long_name='Elasticity of substitution between goods')
phi         $\phi$              (long_name='Probability that a price cannot change')
rho_a       ${\rho_{a}}$        (long_name='Persistence of productivity')
pi_bar      ${\bar{\pi}}$       (long_name='Steady-state inflation')
@#if TAYLOR_RULE
rho_i       ${\rho_{i}}$        (long_name='Interest rate smoothing')
phi_pi      ${\phi_{\pi}}$      (long_name='Taylor rule coefficient on inflation')
phi_y       ${\phi_{y}}$        (long_name='Taylor rule coefficient on the output gap')
@#else
rho_m       ${\rho_{m}}$        (long_name='Persistence of money growth')
@#endif
;

// PARAMETERISE
betta   = 0.99;
sigma   = 1;
varphi  = 1;
psii    = 1;
theta   = 1;
epsilon = 10;
phi     = 0.75;
rho_a   = 0.95;
pi_bar  = 0;
@#if TAYLOR_RULE
rho_i   = 0.8;
phi_pi  = 1.5;
phi_y   = 0;
@#else
rho_m   = 0;
@#endif

// DECLARE MODEL
model;
[name='Euler equation']
C^(-sigma) = betta*R/(C(+1)^sigma*(1+pi(+1)));

[name='Labour supply']
psii*N^varphi = w/C^sigma;

[name='Money demand']
m = theta*R/i*C^sigma;

[name='Real marginal cost']
mc = w/A;

[name='Goods market clearing']
C = Y;

[name='Aggregate production']
Y = A*N/v_p;

[name='Price dispersion']
v_p = (1-phi)*(1+pi_reset)^(-epsilon)*(1+pi)^epsilon + (1+pi)^epsilon*phi*v_p(-1);

[name='Evolution of the price level']
(1+pi)^(1-epsilon) = (1-phi)*(1+pi_reset)^(1-epsilon) + phi;

[name='Reset price']
1+pi_reset = epsilon/(epsilon-1)*x_1/x_2*(1+pi);

[name='First auxiliary variable']
x_1 = mc*Y/C^sigma + phi*betta*(1+pi(+1))^epsilon*x_1(+1);

[name='Second auxiliary variable']
x_2 = Y/C^sigma + phi*betta*(1+pi(+1))^(epsilon-1)*x_2(+1);

[name='Productivity']
log(A) = rho_a*log(A(-1)) + eps_a;

@#if TAYLOR_RULE
[name='Taylor rule']
i = (1-rho_i)*STEADY_STATE(i) + rho_i*i(-1)
    + (1-rho_i)*(phi_pi*(pi-pi_bar) + phi_y*(y_gap-STEADY_STATE(y_gap))) + eps_i;
@#else
[name='Money growth in terms of real balances']
dln_m = (1-rho_m)*pi_bar - pi + rho_m*dln_m(-1) + rho_m*pi(-1) + eps_m;

[name='Growth of real balances']
dln_m = log(m) - log(m(-1));
@#endif

// Definitions
[name='Gross and net nominal interest rate']
R = 1+i;

[name='Real interest rate (Fisher equation)']
1+r = R/(1+pi(+1));

[name='Flexible-price output']
Y_f = (1/psii*(epsilon-1)/epsilon)^(1/(sigma+varphi))*A^((1+varphi)/(sigma+varphi));

[name='Output gap']
y_gap = log(Y) - log(Y_f);
end;

// THE STEADY STATE, in closed form as in the chapter
steady_state_model;
A        = 1;
pi       = pi_bar;
R        = (1+pi_bar)/betta;
i        = R - 1;
r        = 1/betta - 1;
pi_reset = (((1+pi_bar)^(1-epsilon)-phi)/(1-phi))^(1/(1-epsilon)) - 1;
v_p      = (1-phi)*(1+pi_bar)^epsilon/(1+pi_reset)^epsilon/(1-(1+pi_bar)^epsilon*phi);
mc       = (1+pi_reset)/(1+pi_bar)*(epsilon-1)/epsilon
           *(1-phi*betta*(1+pi_bar)^epsilon)/(1-phi*betta*(1+pi_bar)^(epsilon-1));
w        = mc;
N        = (mc*v_p^sigma/psii)^(1/(varphi+sigma));
Y        = N/v_p;
C        = Y;
m        = theta*R/i*Y^sigma;
x_1      = mc*Y^(1-sigma)/(1-phi*betta*(1+pi_bar)^epsilon);
x_2      = Y^(1-sigma)/(1-phi*betta*(1+pi_bar)^(epsilon-1));
Y_f      = (1/psii*(epsilon-1)/epsilon)^(1/(sigma+varphi));
y_gap    = log(Y) - log(Y_f);
@#if !TAYLOR_RULE
dln_m    = 0;
@#endif
end;

steady;
check;
model_diagnostics;

// DECLARE SHOCKS
shocks;
var eps_a; stderr 0.01;
@#if TAYLOR_RULE
var eps_i; stderr 0.0025;      // one percentage point at an annual rate
@#else
var eps_m; stderr 0.01;
@#endif
end;

// SOLVE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=20,nograph);
