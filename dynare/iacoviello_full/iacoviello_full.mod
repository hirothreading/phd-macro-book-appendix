// The extended model of Iacoviello (2005) in its nonlinear form.
//
// The equations are the 32 equilibrium conditions of the chapter, in the same order, and the
// definition of aggregate consumption. All variables are in levels; R and pi are gross and
// quarterly. The digit in a name counts the primes of the chapter's symbol: c is the
// consumption of entrepreneurs, c1 (c') that of patient and c2 (c'') that of impatient
// households.

// DECLARE VARIABLES
var
c           $c$                     (long_name='Consumption, entrepreneurs')
c1          ${c^{\prime}}$          (long_name='Consumption, patient households')
c2          ${c^{\prime\prime}}$    (long_name='Consumption, impatient households')
h           $h$                     (long_name='Housing, entrepreneurs')
h1          ${h^{\prime}}$          (long_name='Housing, patient households')
h2          ${h^{\prime\prime}}$    (long_name='Housing, impatient households')
L1          ${L^{\prime}}$          (long_name='Labour, patient households')
L2          ${L^{\prime\prime}}$    (long_name='Labour, impatient households')
I           $I$                     (long_name='Investment')
K           $K$                     (long_name='Capital at the end of the period')
Y           $Y$                     (long_name='Output')
X           $X$                     (long_name='Markup')
b           $b$                     (long_name='Real debt, entrepreneurs')
b2          ${b^{\prime\prime}}$    (long_name='Real debt, impatient households')
q           $q$                     (long_name='House price')
R           $R$                     (long_name='Nominal interest rate')
w1          ${w^{\prime}}$          (long_name='Real wage, patient households')
w2          ${w^{\prime\prime}}$    (long_name='Real wage, impatient households')
pi          $\pi$                   (long_name='Inflation')
pi_star     ${\pi^{*}}$             (long_name='Relative reset price')
z_1         ${z_{1}}$               (long_name='First auxiliary variable of the reset price')
z_2         ${z_{2}}$               (long_name='Second auxiliary variable of the reset price')
v_p         ${v^{p}}$               (long_name='Price dispersion')
v           $v$                     (long_name='Shadow value of capital')
lambda      $\lambda$               (long_name='Multiplier on the borrowing constraint, entrepreneurs')
lambda2     ${\lambda^{\prime\prime}}$ (long_name='Multiplier on the borrowing constraint, impatient households')
j           $j$                     (long_name='Weight on housing in utility')
A           $A$                     (long_name='Productivity')
xi_e        ${\xi_{e}}$             (long_name='Housing adjustment cost, entrepreneurs')
xi_k        ${\xi_{k}}$             (long_name='Capital adjustment cost')
xi_h1       ${\xi_{h}^{\prime}}$    (long_name='Housing adjustment cost, patient households')
xi_h2       ${\xi_{h}^{\prime\prime}}$ (long_name='Housing adjustment cost, impatient households')
C           $C$                     (long_name='Aggregate consumption')
;

// EXOGENOUS SHOCKS
varexo
eps_R       ${\ln e_{R}}$           (long_name='Monetary policy shock')
eps_j       ${\epsilon_{j}}$        (long_name='Housing preference shock, in standard deviations')
eps_A       ${\epsilon_{A}}$        (long_name='Productivity shock, in standard deviations')
;

// PARAMETERS
parameters
betta       $\beta$                 (long_name='Discount factor, patient households')
gammma      $\gamma$                (long_name='Discount factor, entrepreneurs')
betta2      ${\beta^{\prime\prime}}$ (long_name='Discount factor, impatient households')
eta         $\eta$                  (long_name='Exponent on labour in utility')
j_bar       $j$                     (long_name='Steady-state weight on housing in utility')
mu          $\mu$                   (long_name='Capital share')
upsilon     $\upsilon$              (long_name='Housing share')
alphha      $\alpha$                (long_name='Share of patient households in labour income')
delta       $\delta$                (long_name='Depreciation rate')
psii        $\psi$                  (long_name='Capital adjustment cost')
phi_e       ${\phi_{e}}$            (long_name='Housing adjustment cost, entrepreneurs')
phi_h       ${\phi_{h}}$            (long_name='Housing adjustment cost, households')
m           $m$                     (long_name='Loan-to-value ratio, entrepreneurs')
m2          ${m^{\prime\prime}}$    (long_name='Loan-to-value ratio, impatient households')
X_bar       ${\bar{X}}$             (long_name='Steady-state markup')
epsilon     $\epsilon$              (long_name='Elasticity of substitution between goods')
theta       $\theta$                (long_name='Probability that a price cannot change')
r_R         ${r_{R}}$               (long_name='Policy rule: smoothing')
r_pi        ${r_{\pi}}$             (long_name='Policy rule: inflation')
r_Y         ${r_{Y}}$               (long_name='Policy rule: output')
rho_j       ${\rho_{j}}$            (long_name='Persistence of the housing preference')
rho_A       ${\rho_{A}}$            (long_name='Persistence of productivity')
H           $H$                     (long_name='Stock of housing')
A_bar       $A$                     (long_name='Steady-state productivity')
s_j         ${s_{j}}$               (long_name='Standard deviation of the housing preference shock')
s_A         ${s_{A}}$               (long_name='Standard deviation of the productivity shock')
;

// CALIBRATED PARAMETERS
betta   = 0.99;
gammma  = 0.98;
betta2  = 0.95;
eta     = 1.01;
j_bar   = 0.1;
mu      = 0.3;
upsilon = 0.03;
delta   = 0.03;
psii    = 2;
phi_e   = 0;
phi_h   = 0;
X_bar   = 1.05;
epsilon = X_bar/(X_bar - 1);
theta   = 0.75;
H       = 1;

// ESTIMATED PARAMETERS (Iacoviello, 2005), except rho_A, for which he finds 0.03
alphha  = 0.64;
m       = 0.89;
m2      = 0.55;
r_R     = 0.73;
r_pi    = 0.27;
r_Y     = 0.13;
rho_j   = 0.85;
rho_A   = 0.803;
s_j     = 0.2489*j_bar;         // 24.89 percent of steady state
// A_bar and s_A depend on the steady state and are set with it, below. Dynare warns that they
// have no value yet; the warning can be ignored.

// DECLARE MODEL
model;
[name='Labour supply, patient households']
w1/c1 = L1^(eta-1);

[name='Euler equation, patient households']
1/c1 = betta/c1(+1)*R/pi(+1);

[name='Labour supply, impatient households']
w2/c2 = L2^(eta-1);

[name='Euler equation, impatient households']
1/c2 = betta2/c2(+1)*R/pi(+1) + R*lambda2;

[name='Euler equation, entrepreneurs']
1/c = gammma/c(+1)*R/pi(+1) + lambda*R;

[name='Housing, patient households']
q/c1*(1 + phi_h*(h1-h1(-1))/h1(-1)) = j/h1
    + betta*q(+1)/c1(+1)*(1 - phi_h/2*((h1(+1)-h1)/h1)^2 + phi_h*(h1(+1)-h1)/h1*h1(+1)/h1);

[name='Housing, impatient households']
q/c2*(1 + phi_h*(h2-h2(-1))/h2(-1)) = j/h2
    + betta2*q(+1)/c2(+1)*(1 - phi_h/2*((h2(+1)-h2)/h2)^2 + phi_h*(h2(+1)-h2)/h2*h2(+1)/h2)
    + m2*lambda2*q(+1)*pi(+1);

[name='Housing, entrepreneurs']
q/c*(1 + phi_e*(h-h(-1))/h(-1)) =
    gammma/c(+1)*(upsilon*Y(+1)*v_p(+1)/(h*X(+1)) + q(+1) - phi_e*q(+1)/2*((h(+1)-h)/h)^2
                  + phi_e*(h(+1)-h)/h*q(+1)*h(+1)/h)
    + m*lambda*q(+1)*pi(+1);

[name='Labour demand, patient households']
w1 = alphha*(1-mu-upsilon)*Y*v_p/(L1*X);

[name='Labour demand, impatient households']
w2 = (1-alphha)*(1-mu-upsilon)*Y*v_p/(L2*X);

[name='Investment']
v = 1/c*(1 + psii/delta*(I/K(-1)-delta));

[name='Capital']
v = gammma/c(+1)*(psii/delta*(I(+1)/K-delta)*I(+1)/K - psii/(2*delta)*(I(+1)/K-delta)^2)
    + gammma*(mu*Y(+1)*v_p(+1)/(c(+1)*K*X(+1)) + (1-delta)*v(+1));

[name='Borrowing constraint, entrepreneurs']
b = m*q(+1)*h*pi(+1)/R;

[name='Borrowing constraint, impatient households']
b2 = m2*q(+1)*h2*pi(+1)/R;

[name='Budget constraint, entrepreneurs']
b = c + q*(h-h(-1)) + R(-1)*b(-1)/pi + w1*L1 + w2*L2 + I + xi_e + xi_k - Y*v_p/X;

[name='Budget constraint, impatient households']
b2 = c2 + q*(h2-h2(-1)) + R(-1)*b2(-1)/pi - w2*L2 + xi_h2;

// The stochastic discount factor of the retailers is that of the patient households
[name='First auxiliary variable']
z_1 = Y/X + theta*betta*c1/c1(+1)*pi(+1)^epsilon*z_1(+1);

[name='Second auxiliary variable']
z_2 = Y + theta*betta*c1/c1(+1)*pi(+1)^(epsilon-1)*z_2(+1);

[name='Reset price']
pi_star = epsilon/(epsilon-1)*z_1/z_2;

[name='Evolution of the price level']
1 = theta*pi^(epsilon-1) + (1-theta)*pi_star^(1-epsilon);

[name='Price dispersion']
v_p = (1-theta)*pi_star^(-epsilon) + theta*pi^epsilon*v_p(-1);

[name='Monetary policy rule']
R = STEADY_STATE(R)^(1-r_R)*R(-1)^r_R
    *(pi(-1)^(1+r_pi)*(Y(-1)/STEADY_STATE(Y))^r_Y)^(1-r_R)*exp(eps_R);

[name='Production']
Y*v_p = A*K(-1)^mu*h(-1)^upsilon*L1^(alphha*(1-mu-upsilon))*L2^((1-alphha)*(1-mu-upsilon));

[name='Law of motion of capital']
K = I + (1-delta)*K(-1);

[name='Resource constraint']
Y = c + c1 + c2 + I + xi_e + xi_k + xi_h1 + xi_h2;

[name='Housing market clearing']
H = h + h1 + h2;

[name='Housing adjustment cost, entrepreneurs']
xi_e = phi_e/2*((h-h(-1))/h(-1))^2*q*h(-1);

[name='Housing adjustment cost, patient households']
xi_h1 = phi_h/2*((h1-h1(-1))/h1(-1))^2*q*h1(-1);

[name='Housing adjustment cost, impatient households']
xi_h2 = phi_h/2*((h2-h2(-1))/h2(-1))^2*q*h2(-1);

[name='Capital adjustment cost']
xi_k = psii/(2*delta)*(I/K(-1)-delta)^2*K(-1);

[name='Housing preference']
j = (1-rho_j)*j_bar + rho_j*j(-1) + s_j*eps_j;

[name='Productivity']
A = (1-rho_A)*A_bar + rho_A*A(-1) + s_A*eps_A;

// Definition
[name='Aggregate consumption']
C = c + c1 + c2;
end;

// THE STEADY STATE, in closed form as in the chapter: Y = 1, and A_bar follows from it.
// qh, qh1 and qh2 are the values of the three housing stocks.
steady_state_model;
Y       = 1;
X       = X_bar;
R       = 1/betta;
pi      = 1;
pi_star = 1;
v_p     = 1;
j       = j_bar;
K       = mu/(X_bar*(1/gammma - (1-delta)));
I       = delta*K;
qh      = gammma*upsilon/(1 - gammma - (betta-gammma)*m)/X_bar;
c       = m*qh*(betta-1) + (mu+upsilon)/X_bar - delta*K;
c2      = (1-alphha)*(1-mu-upsilon)/X_bar
          /(1 - j_bar*m2*(betta-1)/(1 - betta2 - m2*(betta-betta2)));
c1      = 1 - c - c2 - delta*K;
C       = c + c1 + c2;
L1      = (alphha*(1-mu-upsilon)/(c1*X_bar))^(1/eta);
L2      = ((1-alphha)*(1-mu-upsilon)/(c2*X_bar))^(1/eta);
w1      = c1*L1^(eta-1);
w2      = c2*L2^(eta-1);
qh1     = j_bar*c1/(1-betta);
qh2     = j_bar*c2/(1 - betta2 - m2*(betta-betta2));
q       = (qh + qh1 + qh2)/H;
h       = qh/q;
h1      = qh1/q;
h2      = qh2/q;
b       = betta*m*q*h;
b2      = betta*m2*q*h2;
lambda  = (betta-gammma)/c;
lambda2 = (betta-betta2)/c2;
v       = 1/c;
z_1     = Y/X/(1-theta*betta);
z_2     = Y/(1-theta*betta);
A_bar   = 1/(K^mu*h^upsilon*L1^(alphha*(1-mu-upsilon))*L2^((1-alphha)*(1-mu-upsilon)));
s_A     = 0.0224*A_bar;         // 2.24 percent of steady state
A       = A_bar;
xi_e    = 0;
xi_k    = 0;
xi_h1   = 0;
xi_h2   = 0;
end;

steady;
check;
model_diagnostics;

// DECLARE SHOCKS
shocks;
var eps_R; stderr 0.0029;       // 0.29 percent on a quarterly basis
var eps_j; stderr 1;
var eps_A; stderr 1;
end;

// SOLVE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=40,nograph);
