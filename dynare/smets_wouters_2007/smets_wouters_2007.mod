// The model of Smets and Wouters (2007), estimated on US data, 1966Q1 to 2004Q4

// DECLARE VARIABLES
// in percentage deviations from the balanced growth path; rates are quarterly
var
Y           $\hat{Y}$                   (long_name='Output')
C           $\hat{C}$                   (long_name='Consumption')
I           $\hat{I}$                   (long_name='Investment')
Q           $\hat{Q}$                   (long_name='Value of capital')
K_s         $\hat{K}^s$                 (long_name='Capital services')
K           $\hat{K}$                   (long_name='Installed capital')
z           $z$                         (long_name='Capacity utilisation')
R_k         $\hat{R}^k$                 (long_name='Rental rate of capital')
mu_p        $\hat{\mu}^p$               (long_name='Price mark-up')
pi          $\hat{\pi}$                 (long_name='Inflation')
mu_w        $\hat{\mu}^w$               (long_name='Wage mark-up')
w           $\hat{w}$                   (long_name='Real wage')
L           $\hat{L}$                   (long_name='Hours')
R           $\hat{R}$                   (long_name='Nominal interest rate')
// THE ECONOMY WITH FLEXIBLE PRICES AND WAGES
Y_f         $\hat{Y}^f$                 (long_name='Potential output')
C_f         $\hat{C}^f$                 (long_name='Consumption, flexible')
I_f         $\hat{I}^f$                 (long_name='Investment, flexible')
Q_f         $\hat{Q}^f$                 (long_name='Value of capital, flexible')
K_s_f       $\hat{K}^{s,f}$             (long_name='Capital services, flexible')
K_f         $\hat{K}^f$                 (long_name='Installed capital, flexible')
z_f         $z^f$                       (long_name='Capacity utilisation, flexible')
R_k_f       $\hat{R}^{k,f}$             (long_name='Rental rate of capital, flexible')
w_f         $\hat{w}^f$                 (long_name='Real wage, flexible')
L_f         $\hat{L}^f$                 (long_name='Hours, flexible')
r_f         $\hat{r}^f$                 (long_name='Real interest rate, flexible')
// DISTURBANCES
eps_a       $\epsilon^a$                (long_name='Total factor productivity')
eps_b       $\epsilon^b$                (long_name='Risk premium')
eps_g       $\epsilon^g$                (long_name='Exogenous spending')
eps_i       $\epsilon^i$                (long_name='Investment-specific technology')
eps_r       $\epsilon^r$                (long_name='Monetary policy')
eps_p       $\epsilon^p$                (long_name='Price mark-up disturbance')
eps_w       $\epsilon^w$                (long_name='Wage mark-up disturbance')
// OBSERVED SERIES
dlGDP dlCONS dlINV dlWAG lHOURS dlP FEDFUNDS
;
// EXOGENOUS SHOCKS
// A positive eta_b is a fall in the risk premium, measured by its direct effect on consumption
varexo
eta_a       $\eta^a$                    (long_name='Productivity')
eta_b       $\eta^b$                    (long_name='Risk premium')
eta_g       $\eta^g$                    (long_name='Exogenous spending')
eta_i       $\eta^i$                    (long_name='Investment')
eta_r       $\eta^r$                    (long_name='Monetary policy')
eta_p       $\eta^p$                    (long_name='Price mark-up')
eta_w       $\eta^w$                    (long_name='Wage mark-up')
;

// PARAMETERS
parameters
// Fixed in the estimation
delta       $\delta$                    (long_name='Depreciation rate')
G_y         $G_y$                       (long_name='Exogenous spending over output')
Phi_w       $\Phi_w$                    (long_name='Steady-state gross wage mark-up')
curv_p      $\varepsilon_p$             (long_name='Curvature of the goods market aggregator')
curv_w      $\varepsilon_w$             (long_name='Curvature of the labour market aggregator')
// Estimated
varphi      $\varphi$                   (long_name='Elasticity of the investment adjustment cost')
sigma_c     $\sigma_c$                  (long_name='Inverse elasticity of intertemporal substitution')
lambda      $\lambda$                   (long_name='Habit formation')
xi_w        $\xi_w$                     (long_name='Wage stickiness')
sigma_l     $\sigma_l$                  (long_name='Inverse Frisch elasticity')
xi_p        $\xi_p$                     (long_name='Price stickiness')
iota_w      $\iota_w$                   (long_name='Wage indexation')
iota_p      $\iota_p$                   (long_name='Price indexation')
psi         $\psi$                      (long_name='Cost of changing capacity utilisation')
Phi_p       $\Phi_p$                    (long_name='One plus the share of fixed costs')
R_pi        $R_\pi$                     (long_name='Policy response to inflation')
rho         $\rho$                      (long_name='Interest rate smoothing')
R_y         $R_y$                       (long_name='Policy response to the output gap')
R_dy        $R_{\Delta y}$              (long_name='Policy response to the change in the output gap')
pi_bar      $\bar{\pi}$                 (long_name='Steady-state inflation')
beta_rate   $100(\beta^{-1}-1)$         (long_name='Discount rate')
l_bar       $\bar{l}$                   (long_name='Steady-state hours')
gamma_bar   $\bar{\gamma}$              (long_name='Trend growth')
alpha       $\alpha$                    (long_name='Capital share')
rho_a       $\rho_a$                    (long_name='Persistence, productivity')
rho_b       $\rho_b$                    (long_name='Persistence, risk premium')
rho_g       $\rho_g$                    (long_name='Persistence, exogenous spending')
rho_I       $\rho_I$                    (long_name='Persistence, investment')
rho_r       $\rho_r$                    (long_name='Persistence, monetary policy')
rho_p       $\rho_p$                    (long_name='Persistence, price mark-up')
rho_w       $\rho_w$                    (long_name='Persistence, wage mark-up')
mu_ma_p     $\mu_p$                     (long_name='Moving average, price mark-up')
mu_ma_w     $\mu_w$                     (long_name='Moving average, wage mark-up')
rho_ga      $\rho_{ga}$                 (long_name='Response of spending to productivity')
;
// PARAMETERISE
delta = 0.025;
G_y = 0.18;
Phi_w = 1.5;
curv_p = 10;
curv_w = 10;

// DECLARE MODEL
model(linear);

// STEADY STATE
#gamma = 1 + gamma_bar/100;
#beta = 1/(1 + beta_rate/100);
#beta_g = beta*gamma^(1-sigma_c);               // discount factor on the growth path
#h = lambda/gamma;
#R_k_ss = gamma^sigma_c/beta - (1-delta);
#K_y = alpha/R_k_ss;                            // capital services over output
#I_y = (gamma - 1 + delta)*K_y;
#C_y = 1 - G_y - I_y;
#z_y = R_k_ss*K_y;
#WL_C = (1-alpha)/(Phi_w*C_y);                  // wage bill of the households over consumption

// COEFFICIENTS OF THE EQUATIONS
#C_1 = h/(1+h);
#C_2 = (sigma_c-1)*WL_C/(sigma_c*(1+h));
#C_3 = (1-h)/((1+h)*sigma_c);
#I_1 = 1/(1+beta_g);
#I_2 = 1/((1+beta_g)*gamma^2*varphi);
#Q_1 = (1-delta)/(R_k_ss + 1-delta);
#K_1 = (1-delta)/gamma;
#K_2 = (1-K_1)*(1+beta_g)*gamma^2*varphi;
#z_1 = (1-psi)/psi;
#pi_1 = iota_p/(1+beta_g*iota_p);
#pi_2 = beta_g/(1+beta_g*iota_p);
#pi_3 = (1-beta_g*xi_p)*(1-xi_p)/((1+beta_g*iota_p)*xi_p*((Phi_p-1)*curv_p+1));
#W_1 = 1/(1+beta_g);
#W_2 = (1+beta_g*iota_w)/(1+beta_g);
#W_3 = iota_w/(1+beta_g);
#W_4 = (1-beta_g*xi_w)*(1-xi_w)/((1+beta_g)*xi_w*((Phi_w-1)*curv_w+1));

[name='Production']
Y = Phi_p*(alpha*K_s + (1-alpha)*L + eps_a);
[name='Capital services']
K_s = K(-1) + z;
[name='Capacity utilisation']
z = z_1*R_k;
[name='Rental rate of capital']
R_k = -(K_s - L) + w;
[name='Resource constraint']
Y = C_y*C + I_y*I + z_y*z + eps_g;
[name='Consumption']
C = C_1*C(-1) + (1-C_1)*C(+1) + C_2*(L - L(+1)) - C_3*(R - pi(+1) + eps_b);
[name='Investment']
I = I_1*I(-1) + (1-I_1)*I(+1) + I_2*Q + eps_i;
[name='Value of capital']
Q = Q_1*Q(+1) + (1-Q_1)*R_k(+1) - (R - pi(+1) + eps_b);
[name='Installed capital']
K = K_1*K(-1) + (1-K_1)*I + K_2*eps_i;
[name='Price mark-up']
mu_p = alpha*(K_s - L) + eps_a - w;
[name='Price Phillips curve']
pi = pi_1*pi(-1) + pi_2*pi(+1) - pi_3*mu_p + eps_p;
[name='Wage mark-up']
mu_w = w - (sigma_l*L + (C - h*C(-1))/(1-h));
[name='Wage equation']
w = W_1*w(-1) + (1-W_1)*(w(+1) + pi(+1)) - W_2*pi + W_3*pi(-1) - W_4*mu_w + eps_w;
[name='Monetary policy']
R = rho*R(-1) + (1-rho)*(R_pi*pi + R_y*(Y - Y_f)) + R_dy*((Y - Y_f) - (Y(-1) - Y_f(-1))) + eps_r;

// With flexible prices and wages and no mark-up disturbances, both mark-ups are constant
[name='Production, flexible']
Y_f = Phi_p*(alpha*K_s_f + (1-alpha)*L_f + eps_a);
[name='Capital services, flexible']
K_s_f = K_f(-1) + z_f;
[name='Capacity utilisation, flexible']
z_f = z_1*R_k_f;
[name='Rental rate of capital, flexible']
R_k_f = -(K_s_f - L_f) + w_f;
[name='Resource constraint, flexible']
Y_f = C_y*C_f + I_y*I_f + z_y*z_f + eps_g;
[name='Consumption, flexible']
C_f = C_1*C_f(-1) + (1-C_1)*C_f(+1) + C_2*(L_f - L_f(+1)) - C_3*(r_f + eps_b);
[name='Investment, flexible']
I_f = I_1*I_f(-1) + (1-I_1)*I_f(+1) + I_2*Q_f + eps_i;
[name='Value of capital, flexible']
Q_f = Q_1*Q_f(+1) + (1-Q_1)*R_k_f(+1) - (r_f + eps_b);
[name='Installed capital, flexible']
K_f = K_1*K_f(-1) + (1-K_1)*I_f + K_2*eps_i;
[name='Price mark-up, flexible']
0 = alpha*(K_s_f - L_f) + eps_a - w_f;
[name='Wage mark-up, flexible']
0 = w_f - (sigma_l*L_f + (C_f - h*C_f(-1))/(1-h));

[name='Productivity process']
eps_a = rho_a*eps_a(-1) + eta_a;
[name='Risk premium process']
eps_b = rho_b*eps_b(-1) - eta_b/C_3;
[name='Exogenous spending process']
eps_g = rho_g*eps_g(-1) + eta_g + rho_ga*eta_a;
[name='Investment process']
eps_i = rho_I*eps_i(-1) + eta_i;
[name='Monetary policy process']
eps_r = rho_r*eps_r(-1) + eta_r;
[name='Price mark-up process']
eps_p = rho_p*eps_p(-1) + eta_p - mu_ma_p*eta_p(-1);
[name='Wage mark-up process']
eps_w = rho_w*eps_w(-1) + eta_w - mu_ma_w*eta_w(-1);

// Measurement equation. The steady-state interest rate follows from the other parameters
dlGDP = gamma_bar + Y - Y(-1);
dlCONS = gamma_bar + C - C(-1);
dlINV = gamma_bar + I - I(-1);
dlWAG = gamma_bar + w - w(-1);
lHOURS = l_bar + L;
dlP = pi_bar + pi;
FEDFUNDS = 100*(gamma^sigma_c*(1 + pi_bar/100)/beta - 1) + R;
end;

varobs dlGDP dlCONS dlINV dlWAG lHOURS dlP FEDFUNDS;

// PRIORS: name, starting value (the mode in the paper), distribution, mean, standard deviation
estimated_params;
varphi,        5.48, normal_pdf,    4,     1.5;
sigma_c,       1.39, normal_pdf,    1.5,   0.375;
lambda,        0.71, beta_pdf,      0.7,   0.1;
xi_w,          0.73, beta_pdf,      0.5,   0.1;
sigma_l,       1.92, normal_pdf,    2,     0.75;
xi_p,          0.65, beta_pdf,      0.5,   0.1;
iota_w,        0.59, beta_pdf,      0.5,   0.15;
iota_p,        0.22, beta_pdf,      0.5,   0.15;
psi,           0.54, beta_pdf,      0.5,   0.15;
Phi_p,         1.61, normal_pdf,    1.25,  0.125;
R_pi,          2.03, normal_pdf,    1.5,   0.25;
rho,           0.81, beta_pdf,      0.75,  0.1;
R_y,           0.08, normal_pdf,    0.125, 0.05;
R_dy,          0.22, normal_pdf,    0.125, 0.05;
pi_bar,        0.81, gamma_pdf,     0.625, 0.1;
beta_rate,     0.16, gamma_pdf,     0.25,  0.1;
l_bar,        -0.10, normal_pdf,    0,     2;
gamma_bar,     0.43, normal_pdf,    0.4,   0.1;
alpha,         0.19, normal_pdf,    0.3,   0.05;
stderr eta_a,  0.45, inv_gamma_pdf, 0.1,   2;
stderr eta_b,  0.24, inv_gamma_pdf, 0.1,   2;
stderr eta_g,  0.52, inv_gamma_pdf, 0.1,   2;
stderr eta_i,  0.45, inv_gamma_pdf, 0.1,   2;
stderr eta_r,  0.24, inv_gamma_pdf, 0.1,   2;
stderr eta_p,  0.14, inv_gamma_pdf, 0.1,   2;
stderr eta_w,  0.24, inv_gamma_pdf, 0.1,   2;
rho_a,         0.95, beta_pdf,      0.5,   0.2;
rho_b,         0.18, beta_pdf,      0.5,   0.2;
rho_g,         0.97, beta_pdf,      0.5,   0.2;
rho_I,         0.71, beta_pdf,      0.5,   0.2;
rho_r,         0.12, beta_pdf,      0.5,   0.2;
rho_p,         0.90, beta_pdf,      0.5,   0.2;
rho_w,         0.97, beta_pdf,      0.5,   0.2;
mu_ma_p,       0.74, beta_pdf,      0.5,   0.2;
mu_ma_w,       0.88, beta_pdf,      0.5,   0.2;
rho_ga,        0.52, beta_pdf,      0.5,   0.2;
end;

// POSTERIOR MODE, and the results at the mode
estimation(datafile='data/us_data.csv', mode_compute=4, mh_replic=0, nograph, nodisplay);
stoch_simul(order=1, irf=20, conditional_variance_decomposition=[1 2 4 10 40 100], nograph, noprint);
shock_decomposition(parameter_set=posterior_mode, nograph) dlGDP;

// METROPOLIS-HASTINGS: two chains, the first fifth of each is dropped
estimation(datafile='data/us_data.csv', mode_compute=0,
           mode_file='smets_wouters_2007/Output/smets_wouters_2007_mode',
           mh_replic=125000, mh_nblocks=2, mh_drop=0.2, mh_jscale=0.3,
           bayesian_irf, irf=20, nograph, nodisplay) Y L pi R;
