// The financial accelerator model of Bernanke, Gertler and Gilchrist (1999), log-linearised.
//
// Every variable is a deviation from steady state in percent. Rates are quarterly, in percentage
// points. Capital is dated by the period in which it is chosen, so K(-1) is the stock that
// produces in t. The case without the financial accelerator is upsilon = 0.

// DECLARE VARIABLES
var
Y           $\hat{Y}$               (long_name='Output')
C           $\hat{C}$               (long_name='Consumption of households')
I           $\hat{I}$               (long_name='Investment')
G           $\hat{G}$               (long_name='Government spending')
C_e         ${\hat{C}^{e}}$         (long_name='Consumption of entrepreneurs')
r           $\hat{r}$               (long_name='Real interest rate')
N           $\hat{N}$               (long_name='Net worth of entrepreneurs')
r_k         ${\hat{r}^{k}}$         (long_name='Return on capital')
Q           $\hat{Q}$               (long_name='Price of capital')
X           $\hat{X}$               (long_name='Markup of price over marginal cost')
K           $\hat{K}$               (long_name='Capital at the end of the period')
H           $\hat{H}$               (long_name='Hours worked')
pi          $\hat{\pi}$             (long_name='Inflation')
r_n         ${\hat{r}^{n}}$         (long_name='Nominal interest rate')
A           $\hat{A}$               (long_name='Productivity')
premium     $premium$               (long_name='External finance premium')
;

// EXOGENOUS SHOCKS
varexo
eps_r       ${\epsilon_{r}}$        (long_name='Monetary policy shock')
eps_a       ${\epsilon_{a}}$        (long_name='Productivity shock')
eps_g       ${\epsilon_{g}}$        (long_name='Government spending shock')
eps_n       ${\epsilon_{n}}$        (long_name='Net worth shock')
;

// PARAMETERS
parameters
betta       $\beta$                 (long_name='Discount factor')
eta         $\eta$                  (long_name='Frisch elasticity of labour supply')
alphha      $\alpha$                (long_name='Capital share of output')
labour_share ${(1-\alpha)\Omega}$   (long_name='Share of household labour')
delta       $\delta$                (long_name='Depreciation rate')
C_Y         ${\bar{C}/\bar{Y}}$     (long_name='Steady-state share of household consumption')
I_Y         ${\bar{I}/\bar{Y}}$     (long_name='Steady-state share of investment')
G_Y         ${\bar{G}/\bar{Y}}$     (long_name='Steady-state share of government spending')
Ce_Y        ${\bar{C}^{e}/\bar{Y}}$ (long_name='Steady-state share of entrepreneurial consumption')
K_N         ${\bar{K}/\bar{N}}$     (long_name='Steady-state ratio of capital to net worth')
R_bar       $\bar{R}$               (long_name='Steady-state gross risk-free rate')
varphi      $\varphi$               (long_name='Elasticity of the price of capital to I/K')
gam         $\gamma$                (long_name='Survival probability of entrepreneurs')
theta       $\theta$                (long_name='Calvo parameter')
kappa       $\kappa$                (long_name='Slope of the Phillips curve')
rho         $\rho$                  (long_name='Interest rate smoothing')
zeta        $\zeta$                 (long_name='Response of the interest rate to lagged inflation')
epsilon     $\epsilon$              (long_name='Weight of the price of capital in its return')
upsilon     $\upsilon$              (long_name='Elasticity of the premium to leverage')
rho_a       ${\rho_{a}}$            (long_name='Persistence of productivity')
rho_g       ${\rho_{g}}$            (long_name='Persistence of government spending')
s_r         ${s_{r}}$               (long_name='Size of the monetary policy shock')
s_a         ${s_{a}}$               (long_name='Size of the productivity shock')
s_g         ${s_{g}}$               (long_name='Size of the government spending shock')
;

// PARAMETERISE
betta        = 0.99;
eta          = 3;
alphha       = 0.35;
labour_share = 0.64;
delta        = 0.025;
C_Y          = 0.51;
I_Y          = 0.18;
G_Y          = 0.20;
Ce_Y         = 0.11;
K_N          = 2;
R_bar        = 1/betta;
varphi       = 0.25;
gam          = 1 - 0.0272;
theta        = 0.75;
kappa        = (1-theta)*(1-theta*betta)/theta;
rho          = 0.9;
zeta         = 0.11;
epsilon      = 0.96;
upsilon      = 0.2;
rho_a        = 1;
rho_g        = 0.95;
s_r          = -0.25/4;     // a cut of 25 basis points at an annual rate
s_a          = 1;
s_g          = 1;

// DECLARE MODEL
model(linear);
// Aggregate demand
[name='Resource constraint']
Y = C_Y*C + I_Y*I + G_Y*G + Ce_Y*C_e;

[name='Consumption Euler equation']
C = C(+1) - r;

[name='Consumption of entrepreneurs']
C_e = N;

[name='External finance premium']
r_k(+1) - r = -upsilon*(N - (Q + K));

[name='Return on capital']
r_k = (1-epsilon)*(Y - K(-1) - X) + epsilon*Q - Q(-1);

[name='Price of capital']
Q = varphi*(I - K(-1));

// Aggregate supply
[name='Production function']
Y = A + alphha*K(-1) + labour_share*H;

[name='Labour market']
Y - H - X - C = H/eta;

[name='New Keynesian Phillips curve']
pi = -kappa*X + betta*pi(+1);

// State variables
[name='Law of motion of capital']
K = delta*I + (1-delta)*K(-1);

[name='Law of motion of net worth']
N = gam*R_bar*K_N*(r_k - r(-1)) + r(-1) + N(-1) + eps_n;

// Monetary policy and exogenous processes
[name='Interest rate rule']
r_n = rho*r_n(-1) + zeta*pi(-1) + s_r*eps_r;

[name='Fisher equation']
r_n = r + pi(+1);

[name='Productivity']
A = rho_a*A(-1) + s_a*eps_a;

[name='Government spending']
G = rho_g*G(-1) + s_g*eps_g;

// Definition
[name='Definition of the premium']
premium = r_k(+1) - r;
end;

steady;
check;

// DECLARE SHOCKS
shocks;
var eps_r; stderr 1;
var eps_a; stderr 1;
var eps_g; stderr 1;
var eps_n; stderr 1;
end;

// SOLVE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=13,nograph);
