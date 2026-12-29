// The simple credit cycles model of Kiyotaki and Moore (1997) in its nonlinear form. Dynare
// linearises it.
//
// The equations are the eight equilibrium conditions of the chapter, with both constraints
// binding, and the definition of output. All variables are in levels. A 1 in a name stands for
// the prime of the chapter's symbol: k is the land of farmers, k1 (k') that of gatherers. Land is
// chosen in the period and produces in the next one.

// DECLARE VARIABLES
var
x           $x$                     (long_name='Consumption, farmers')
x1          ${x^{\prime}}$          (long_name='Consumption, gatherers')
k           $k$                     (long_name='Land, farmers')
k1          ${k^{\prime}}$          (long_name='Land, gatherers')
b           $b$                     (long_name='Debt, farmers')
q           $q$                     (long_name='Price of land')
mu          $\mu$                   (long_name='Multiplier on the borrowing constraint')
varphi      $\varphi$               (long_name='Multiplier on the consumption constraint')
Y           $Y$                     (long_name='Output')
;

// EXOGENOUS SHOCKS
varexo
epsilon     $\epsilon$              (long_name='Productivity shock, in standard deviations')
;

// PARAMETERS
parameters
betta       $\beta$                 (long_name='Discount factor, farmers')
betta1      ${\beta^{\prime}}$      (long_name='Discount factor, gatherers')
m           $m$                     (long_name='Gatherers per farmer')
K_bar       ${\bar{K}}$             (long_name='Supply of land')
a           $a$                     (long_name='Tradable output of farmers per unit of land')
c           $c$                     (long_name='Non-tradable output of farmers per unit of land')
z           $z$                     (long_name='Constant in the technology of gatherers')
alphha      $\alpha$                (long_name='Curvature of the technology of gatherers')
s_e         ${s_{\epsilon}}$        (long_name='Standard deviation of the productivity shock')
;

// PARAMETERISE
betta  = 0.98;
betta1 = 0.99;
m      = 0.5;
K_bar  = 1;
a      = 0.7;
c      = 0.3;
z      = 0.01;
alphha = 1/3;
// 0.0001 percent. Farmers owe almost the whole value of their land, so the linear solution is
// accurate only for tiny shocks. The size is a parameter and the shock has a unit variance,
// because Dynare skips the responses to shocks with a standard deviation below 5e-7.
s_e    = 1e-6;

// DECLARE MODEL
model;
[name='Debt, farmers']
1 + varphi = (betta*(1+varphi(+1)) + mu)/betta1;

[name='Land, farmers']
q*(1+varphi) + betta*c*varphi(+1) = betta*(1+varphi(+1))*(a + c + q(+1)) + mu*q(+1);

[name='Budget constraint, farmers']
q*(k-k(-1)) + b(-1)/betta1 + x = (1+s_e*epsilon)*(a+c)*k(-1) + b;

[name='Borrowing constraint']
b = betta1*q(+1)*k;

[name='Land, gatherers']
q = betta1*(alphha*(z+k1)^(alphha-1) + q(+1));

[name='Resource constraint']
x + m*x1 = Y;

[name='Land market clearing']
k + m*k1 = K_bar;

[name='Consumption constraint']
x = (1+s_e*epsilon)*c*k(-1);

// Definition
[name='Output']
Y = (1+s_e*epsilon)*((a+c)*k(-1) + m*(z+k1(-1))^alphha);
end;

// THE STEADY STATE, in closed form as in the chapter
steady_state_model;
q      = a/(1-betta1);
k1     = (betta1*alphha/a)^(1/(1-alphha)) - z;
k      = K_bar - m*k1;
b      = betta1*q*k;
x      = c*k;
x1     = a*k/m + (z+k1)^alphha;
varphi = (a*(betta-1) + betta*c)/(a*(1-betta));
mu     = (betta1-betta)*(1+varphi);
Y      = x + m*x1;
end;

steady;
check;
model_diagnostics;

// DECLARE SHOCKS
shocks;
var epsilon; stderr 1;
end;

// SOLVE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=13,nograph);
