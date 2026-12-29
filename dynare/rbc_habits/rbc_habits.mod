// The RBC model with external habits and investment adjustment costs.
// The variables are in levels. k is capital at the start of the period, so k(+1) is k_{t+1}
// in the book, chosen in period t.

var
c            $c$              (long_name='Consumption')
l            $l$              (long_name='Hours')
y            $y$              (long_name='Output')
i            $i$              (long_name='Investment')
k            $k$              (long_name='Capital')
lambda       $\lambda$        (long_name='Marginal utility of consumption')
q            $q$              (long_name='Tobin q')
A            $A$              (long_name='Technology')
;
predetermined_variables k;

varexo
EPS_A        $\epsilon_A$     (long_name='Technology shock')
;

parameters
betta        $\beta$          (long_name='Discount factor')
alphha       $\alpha$         (long_name='Capital share')
delta        $\delta$         (long_name='Depreciation rate')
sigma        $\sigma$         (long_name='Curvature of utility in consumption')
varphi       $\varphi$        (long_name='Inverse Frisch elasticity')
gam          $\gamma$         (long_name='Strength of habits')
kappa        $\kappa$         (long_name='Investment adjustment cost, s_dd(1)')
rho          $\rho$           (long_name='Persistence of technology')
l_ss         $\bar{l}$        (long_name='Steady-state hours')
eta          $\eta$           (long_name='Weight on the disutility of labour')
;

betta  = 0.99;
alphha = 0.36;
delta  = 0.025;
sigma  = 4;
varphi = 1;
rho    = 0.95;
l_ss   = 1/3;
// The run script switches these two on. At zero there are no habits and no adjustment costs.
gam    = 0;
kappa  = 0;

model;
// Adjustment cost s(x) = kappa/2*(x-1)^2, so that s(1) = s'(1) = 0 and s''(1) = kappa
#x        = i/i(-1);
#x_next   = i(+1)/i;
#s        = kappa/2*(x - 1)^2;
#s_d      = kappa*(x - 1);
#s_d_next = kappa*(x_next - 1);

[name='Marginal utility of consumption, external habits']
lambda = c^(-sigma)*c(-1)^(gam*(sigma-1));

[name='Labour supply and demand']
eta*l^varphi = lambda*(1-alphha)*y/l;

[name='Consumption Euler equation']
q*lambda = betta*lambda(+1)*(alphha*y(+1)/k(+1) + (1-delta)*q(+1));

[name='First-order condition for investment']
1 = q*(1 - s - s_d*x) + betta*lambda(+1)/lambda*q(+1)*s_d_next*x_next^2;

[name='Production']
y = A*k^alphha*l^(1-alphha);

[name='Resource constraint']
y = c + i;

[name='Law of motion of capital']
k(+1) = (1-delta)*k + (1 - s)*i;

[name='Technology']
log(A) = rho*log(A(-1)) + EPS_A;
end;

steady_state_model;
A = 1;
q = 1;
l = l_ss;
k = l*(alphha/(1/betta - 1 + delta))^(1/(1-alphha));
y = k^alphha*l^(1-alphha);
i = delta*k;
c = y - i;
lambda = c^(-sigma + gam*(sigma-1));
eta = lambda*(1-alphha)*y/l^(1+varphi);     // makes steady-state hours equal to l_ss
end;

steady;
check;

shocks;
var EPS_A; stderr 0.01;     // one percent
end;

// loglinear: the results are log deviations from steady state
stoch_simul(order=1,loglinear,irf=40,nograph,noprint);
