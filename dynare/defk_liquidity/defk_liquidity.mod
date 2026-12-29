// The liquidity model of Del Negro, Eggertsson, Ferrero and Kiyotaki (2017) in its nonlinear form.
// A shock lowers the resaleability of private equity, phi_t, and the path back to the steady state
// is solved under perfect foresight.
//
// The names of the parameters and variables are those of the chapter. K, N, N_g and L are
// stocks at the end of the period: K is the chapter's K_{t+1}. Interest and inflation rates are
// gross and quarterly.

// DECLARE VARIABLES
var
C           $C$                  (long_name='Consumption')
I           $I$                  (long_name='Investment')
H           $H$                  (long_name='Hours worked')
Y           $Y$                  (long_name='Output')
tau         $\tau$               (long_name='Net taxes')
K           $K$                  (long_name='Capital')
N           $N$                  (long_name='Equity held by households')
N_g         ${N^{g}}$            (long_name='Equity held by the government')
L           $L$                  (long_name='Real value of liquid assets')
R           $R$                  (long_name='Nominal interest rate')
q           $q$                  (long_name='Price of equity')
p_I         ${p^{I}}$            (long_name='Price of investment goods')
w           $w$                  (long_name='Real wage')
r_k         ${r^{k}}$            (long_name='Rental rate of capital')
R_k         ${R^{k}}$            (long_name='Dividend per unit of equity')
mc          $mc$                 (long_name='Real marginal cost')
Lambda      $\Lambda$            (long_name='Premium of liquidity')
Pi          $\Pi$                (long_name='Price inflation')
Pi_w        ${\Pi^{w}}$          (long_name='Wage inflation')
X1_p        ${X_{1}^{p}}$        (long_name='First auxiliary variable of price setting')
X2_p        ${X_{2}^{p}}$        (long_name='Second auxiliary variable of price setting')
X1_w        ${X_{1}^{w}}$        (long_name='First auxiliary variable of wage setting')
X2_w        ${X_{2}^{w}}$        (long_name='Second auxiliary variable of wage setting')
Delta       $\Delta$             (long_name='Effect of price dispersion')
phi         $\phi$               (long_name='Resaleability of equity')
;

// EXOGENOUS SHOCKS
varexo
eps_phi     ${\epsilon_{\phi}}$  (long_name='Liquidity shock')
;

// PARAMETERS
parameters
betta       $\beta$              (long_name='Discount factor')
sigma       $\sigma$             (long_name='Relative risk aversion')
upsilon     $\upsilon$           (long_name='Inverse Frisch elasticity')
omega       $\omega$             (long_name='Weight on the disutility of labour')
varkappa    $\varkappa$          (long_name='Probability of an investment opportunity')
theta       $\theta$             (long_name='Fraction of investment that new equity can finance')
phi_bar     ${\bar{\phi}}$       (long_name='Steady-state resaleability')
delta       $\delta$             (long_name='Depreciation rate')
gammma      $\gamma$             (long_name='Capital share')
A           $A$                  (long_name='Productivity')
S_2         ${S''(1)}$           (long_name='Investment adjustment cost')
zeta_p      ${\zeta_{p}}$        (long_name='Probability that a price cannot change')
zeta_w      ${\zeta_{w}}$        (long_name='Probability that a wage cannot change')
epsilon_p   ${\epsilon_{p}}$     (long_name='Steady-state price markup')
epsilon_w   ${\epsilon_{w}}$     (long_name='Steady-state wage markup')
psi_pi      ${\psi_{\pi}}$       (long_name='Taylor rule response to inflation')
psi_y       ${\psi_{y}}$         (long_name='Taylor rule response to output')
psi_tau     ${\psi_{\tau}}$      (long_name='Tax rule response to net liabilities')
psi_k       ${\psi_{k}}$         (long_name='Response of equity purchases to resaleability')
rho_phi     ${\rho_{\phi}}$      (long_name='Persistence of resaleability')
R_min       ${R_{min}}$          (long_name='Lower bound on the nominal interest rate')
debt_ratio  ${\bar{B}/(4\bar{P}\bar{Y})}$ (long_name='Steady-state debt over annual output')
// implied by the steady state
Gamma       $\Gamma$             (long_name='Fixed cost of production')
I_bar       ${\bar{I}}$          (long_name='Steady-state investment')
Y_bar       ${\bar{Y}}$          (long_name='Steady-state output')
R_bar       ${\bar{R}}$          (long_name='Steady-state nominal interest rate')
L_bar       ${\bar{L}}$          (long_name='Steady-state liquid assets')
tau_bar     ${\bar{\tau}}$       (long_name='Steady-state net taxes')
;

// PARAMETERISE: see README.md for the source of each value
betta      = 0.9934;
sigma      = 1;
upsilon    = 1;
omega      = 1;
varkappa   = 0.00945;
theta      = 0.792;
phi_bar    = 0.309;
delta      = 0.0242;
gammma     = 0.34;
A          = 1;
S_2        = 0.75;
zeta_p     = 0.75;
zeta_w     = 0.75;
epsilon_p  = 0.1;
epsilon_w  = 0.1;
psi_pi     = 1.5;
psi_y      = 0.125;
psi_tau    = 0.1;
psi_k      = -4.801;
rho_phi    = 0.9534;
R_min      = 1;            // 0 switches the zero lower bound off
debt_ratio = 0.4;

// DECLARE MODEL
model;
// The adjustment cost of investment, S(I/I_bar), and its derivative
#S      = S_2/2*(I/I_bar - 1)^2;
#S_1    = S_2*(I/I_bar - 1);
// Debt with interest that the government repays, in real terms
#repay  = R(-1)*L(-1)/Pi;

[name='Taylor rule with the zero lower bound']
R = max(R_bar*Pi^psi_pi*(Y/Y_bar)^psi_y, R_min);

[name='Government purchases of private equity']
N_g = psi_k*(phi - phi_bar);

[name='Law of motion of capital']
K = (1 - delta)*K(-1) + I;

[name='Ownership of capital']
K = N + N_g;

[name='Resource constraint']
Y = C + (1 + S)*I;

[name='Premium of liquidity']
Lambda = varkappa*(q - p_I)/(p_I - theta*q);

[name='Euler equation for bonds']
C^(-sigma) = betta*C(+1)^(-sigma)*R/Pi(+1)*(1 + Lambda(+1));

[name='Euler equation for equity']
C^(-sigma) = betta*C(+1)^(-sigma)*(R_k(+1) + (1 - delta)*q(+1)
             + Lambda(+1)*(R_k(+1) + phi(+1)*(1 - delta)*q(+1)))/q;

[name='Financing constraint of investment']
I = varkappa*((R_k + (1 - delta)*q*phi)*N(-1) + repay - tau)/(p_I - theta*q);

[name='Wage setting']
((1 - zeta_w*Pi_w^(1/epsilon_w))/(1 - zeta_w))^(-epsilon_w - (1 + epsilon_w)*upsilon) = X1_w/X2_w;

[name='Expected disutility of work']
X1_w = omega/(1 - varkappa)^upsilon*H^(1 + upsilon)
       + betta*zeta_w*Pi_w(+1)^((1 + epsilon_w)*(1 + upsilon)/epsilon_w)*X1_w(+1);

[name='Expected marginal wage revenue']
X2_w = C^(-sigma)*w*H/(1 + epsilon_w) + betta*zeta_w*Pi_w(+1)^(1/epsilon_w)*X2_w(+1);

[name='Capital-labour ratio']
K(-1)/H = gammma/(1 - gammma)*w/r_k;

[name='Real marginal cost']
mc = (r_k/gammma)^gammma*(w/(1 - gammma))^(1 - gammma)/A;

[name='Price setting']
((1 - zeta_p*Pi^(1/epsilon_p))/(1 - zeta_p))^(-epsilon_p) = X1_p/X2_p;

[name='Expected marginal cost']
X1_p = C^(-sigma)*Y*mc + betta*zeta_p*Pi(+1)^((1 + epsilon_p)/epsilon_p)*X1_p(+1);

[name='Expected marginal revenue']
X2_p = C^(-sigma)*Y/(1 + epsilon_p) + betta*zeta_p*Pi(+1)^(1/epsilon_p)*X2_p(+1);

[name='Real wage']
w/w(-1) = Pi_w/Pi;

[name='Aggregate production function']
A*K(-1)^gammma*H^(1 - gammma) - Gamma = Delta*Y;

[name='Price dispersion']
Delta = zeta_p*Delta(-1)*Pi^((1 + epsilon_p)/epsilon_p)
        + (1 - zeta_p)*((1 - zeta_p*Pi^(1/epsilon_p))/(1 - zeta_p))^(1 + epsilon_p);

[name='Price of investment goods']
p_I = 1 + S + S_1*I/I_bar;

[name='Dividend per unit of equity']
R_k = r_k + (Y - w*H - r_k*K(-1) + p_I*I - I*(1 + S))/K(-1);

[name='Government budget constraint']
q*N_g + repay = tau + (R_k + (1 - delta)*q)*N_g(-1) + L;

[name='Tax rule']
tau - tau_bar = psi_tau*(repay - R_bar*L_bar - q*N_g(-1));

[name='Resaleability']
phi = (1 - rho_phi)*phi_bar + rho_phi*phi(-1) + eps_phi;
end;

// The steady state in closed form. The financing constraint gives r_k = a - b*q. With it, the
// Euler equation for equity is a quadratic in q, and q is the root just above 1.
steady_state_model;
phi      = phi_bar;
Pi       = 1;
Pi_w     = 1;
Delta    = 1;
p_I      = 1;
N_g      = 0;
mc       = 1/(1 + epsilon_p);
scale    = varkappa*(1 + 4*debt_ratio/gammma);
a        = delta/scale;
b        = (delta*theta + varkappa*(1 - delta)*phi_bar)/scale;
c        = phi_bar*(1 - delta) - b;
quad_2   = theta/betta - theta*(1 - delta - b) + varkappa*c;
quad_1   = 1 - delta - b - a*theta + varkappa*(a - c) - 1/betta;
quad_0   = a*(1 - varkappa);
q        = (-quad_1 - sqrt(quad_1^2 - 4*quad_2*quad_0))/(2*quad_2);
r_k      = a - b*q;
R_k      = r_k;
Lambda   = varkappa*(q - 1)/(1 - theta*q);
R        = 1/(betta*(1 + Lambda));
w        = (1 - gammma)*(A*mc*(gammma/r_k)^gammma)^(1/(1 - gammma));
K_Y      = gammma/r_k;                              // capital, hours and consumption over output
H_Y      = K_Y*r_k*(1 - gammma)/(gammma*w);
C_Y      = 1 - delta*K_Y;
Y        = (w/((1 + epsilon_w)*omega*(H_Y/(1 - varkappa))^upsilon*C_Y^sigma))^(1/(upsilon + sigma));
K        = K_Y*Y;
N        = K;
H        = H_Y*Y;
C        = C_Y*Y;
I        = delta*K;
L        = 4*debt_ratio*Y;
tau      = (R - 1)*L;
X2_p     = C^(-sigma)*Y/(1 + epsilon_p)/(1 - betta*zeta_p);
X1_p     = X2_p;
X2_w     = C^(-sigma)*w*H/(1 + epsilon_w)/(1 - betta*zeta_w);
X1_w     = X2_w;
Gamma    = A*K^gammma*H^(1 - gammma) - Y;           // so that profits are zero
I_bar    = I;
Y_bar    = Y;
R_bar    = R;
L_bar    = L;
tau_bar  = tau;
end;

steady;
resid;

// The shock arrives in period 1, and nobody expects another one.
shocks;
var eps_phi; periods 1; values -0.218;
end;

perfect_foresight_setup(periods = 600);
perfect_foresight_solver(tolf = 1e-11, tolx = 1e-11);
