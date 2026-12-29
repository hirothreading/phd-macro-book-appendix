// The basic model of Iacoviello (2005) in its nonlinear form. Dynare linearises it.
//
// The equations are the 17 equilibrium conditions of the chapter, in the same order. All
// variables are in levels; R and pi are gross and quarterly. A 1 in a name stands for the prime
// of the chapter's symbol: c is the consumption of entrepreneurs, c1 (c') that of patient
// households.

// DECLARE VARIABLES
var
c1          ${c^{\prime}}$          (long_name='Consumption, patient households')
h1          ${h^{\prime}}$          (long_name='Housing, patient households')
L           $L$                     (long_name='Labour')
c           $c$                     (long_name='Consumption, entrepreneurs')
h           $h$                     (long_name='Housing, entrepreneurs')
b           $b$                     (long_name='Real debt, entrepreneurs')
Y           $Y$                     (long_name='Output')
X           $X$                     (long_name='Markup')
v_p         ${v^{p}}$               (long_name='Price dispersion')
q           $q$                     (long_name='House price')
w           $w$                     (long_name='Real wage')
R           $R$                     (long_name='Nominal interest rate')
pi          $\pi$                   (long_name='Inflation')
pi_star     ${\pi^{*}}$             (long_name='Relative reset price')
z_1         ${z_{1}}$               (long_name='First auxiliary variable of the reset price')
z_2         ${z_{2}}$               (long_name='Second auxiliary variable of the reset price')
lambda      $\lambda$               (long_name='Multiplier on the borrowing constraint')
;

// EXOGENOUS SHOCKS
varexo
eps_R       ${\ln e_{R}}$           (long_name='Monetary policy shock')
;

// PARAMETERS
parameters
betta       $\beta$                 (long_name='Discount factor, patient households')
gammma      $\gamma$                (long_name='Discount factor, entrepreneurs')
upsilon     $\upsilon$              (long_name='Elasticity of output with respect to housing')
j           $j$                     (long_name='Weight on housing in utility')
m           $m$                     (long_name='Loan-to-value ratio')
eta         $\eta$                  (long_name='Exponent on labour in utility')
theta       $\theta$                (long_name='Probability that a price cannot change')
X_bar       ${\bar{X}}$             (long_name='Steady-state markup')
epsilon     $\epsilon$              (long_name='Elasticity of substitution between goods')
r_R         ${r_{R}}$               (long_name='Policy rule: smoothing')
r_pi        ${r_{\pi}}$             (long_name='Policy rule: inflation')
r_Y         ${r_{Y}}$               (long_name='Policy rule: output')
H           $H$                     (long_name='Stock of housing')
A           $A$                     (long_name='Productivity')
;

// PARAMETERISE
betta   = 0.99;
gammma  = 0.98;
upsilon = 0.03;
j       = 0.1;
m       = 0.89;
eta     = 1.01;
theta   = 0.75;
X_bar   = 1.05;
epsilon = X_bar/(X_bar - 1);
r_R     = 0.73;
r_pi    = 0.27;
r_Y     = 0;
H       = 1;
// A depends on the steady state and is set with it, below. Dynare warns that it has no value
// yet; the warning can be ignored.

// DECLARE MODEL
model;
[name='Housing, patient households']
q/c1 = j/h1 + betta*q(+1)/c1(+1);

[name='Labour supply']
w/c1 = L^(eta-1);

[name='Euler equation, patient households']
1/c1 = betta/c1(+1)*R/pi(+1);

[name='Labour demand']
X*w = (1-upsilon)*A*h(-1)^upsilon*L^(-upsilon);

[name='Housing, entrepreneurs']
q/c = gammma/c(+1)*(upsilon*A*h^(upsilon-1)*L(+1)^(1-upsilon)/X(+1) + q(+1))
      + m*lambda*q(+1)*pi(+1);

[name='Euler equation, entrepreneurs']
1/c = gammma/c(+1)*R/pi(+1) + lambda*R;

[name='Borrowing constraint']
b = m*q(+1)*h*pi(+1)/R;

// The stochastic discount factor of the retailers is that of the patient households
[name='First auxiliary variable']
z_1 = Y/X + theta*betta*c1/c1(+1)*pi(+1)^epsilon*z_1(+1);

[name='Second auxiliary variable']
z_2 = Y + theta*betta*c1/c1(+1)*pi(+1)^(epsilon-1)*z_2(+1);

[name='Reset price']
pi_star = epsilon/(epsilon-1)*z_1/z_2;

[name='Monetary policy rule']
R = STEADY_STATE(R)^(1-r_R)*R(-1)^r_R
    *(pi(-1)^(1+r_pi)*(Y(-1)/STEADY_STATE(Y))^r_Y)^(1-r_R)*exp(eps_R);

[name='Evolution of the price level']
1 = theta*pi^(epsilon-1) + (1-theta)*pi_star^(1-epsilon);

[name='Production']
Y*v_p = A*h(-1)^upsilon*L^(1-upsilon);

[name='Price dispersion']
v_p = (1-theta)*pi_star^(-epsilon) + theta*pi^epsilon*v_p(-1);

[name='Resource constraint']
c + c1 = Y;

[name='Housing market clearing']
h + h1 = H;

[name='Budget constraint, entrepreneurs']
b = c + q*(h-h(-1)) + R(-1)*b(-1)/pi + w*L - Y*v_p/X;
end;

// THE STEADY STATE, in closed form as in the chapter: Y = 1, and A follows from it.
// gamma_e is the paper's m*beta + (1-m)*gamma, and qh the value of the entrepreneurs' housing.
steady_state_model;
Y       = 1;
X       = X_bar;
R       = 1/betta;
pi      = 1;
pi_star = 1;
v_p     = 1;
gamma_e = m*betta + (1-m)*gammma;
qh      = gammma*upsilon/(1-gamma_e)/X_bar;
b       = betta*m*qh;
c       = upsilon/X_bar*(1-m*betta)*(1-gammma)/(1-gamma_e);
c1      = 1 - c;
h       = H/(1 + j/(1-betta)*c1/qh);
h1      = H - h;
q       = qh/h;
L       = ((1-upsilon)/(X_bar*c1))^(1/eta);
w       = (1-upsilon)/(X_bar*L);
A       = 1/(h^upsilon*L^(1-upsilon));
lambda  = (betta-gammma)/c;
z_1     = Y/X/(1-theta*betta);
z_2     = Y/(1-theta*betta);
end;

steady;
check;
model_diagnostics;

// DECLARE SHOCKS
shocks;
var eps_R; stderr 0.0029;       // 0.29 percentage points at a quarterly rate
end;

// SOLVE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=41,nograph);
