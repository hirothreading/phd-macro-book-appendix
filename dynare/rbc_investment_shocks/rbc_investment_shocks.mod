// The RBC model with neutral and investment-specific technology shocks.
// The variables are in levels. k is capital at the start of the period, so k(+1) is k_{t+1}
// in the book, chosen in period t.

var
c            $c$              (long_name='Consumption')
l            $l$              (long_name='Hours')
y            $y$              (long_name='Output')
i            $i$              (long_name='Investment')
k            $k$              (long_name='Capital')
A            $A$              (long_name='Neutral technology')
zeta         $\zeta$          (long_name='Investment-specific technology')
;
predetermined_variables k;

varexo
EPS_A        $\epsilon_A$     (long_name='Neutral technology shock')
EPS_ZETA     $\epsilon_\zeta$ (long_name='Investment-specific technology shock')
;

parameters
betta        $\beta$          (long_name='Discount factor')
alphha       $\alpha$         (long_name='Capital share')
delta        $\delta$         (long_name='Depreciation rate')
varphi       $\varphi$        (long_name='Inverse Frisch elasticity')
rho          $\rho$           (long_name='Persistence of neutral technology')
tau          $\tau$           (long_name='Persistence of investment-specific technology')
l_ss         $\bar{l}$        (long_name='Steady-state hours')
eta          $\eta$           (long_name='Weight on the disutility of labour')
;

betta  = 0.99;
alphha = 0.36;
delta  = 0.025;
varphi = 1;
rho    = 0.95;
tau    = 0.71;
l_ss   = 1/3;
// The labour supply condition in steady state gives eta, about 7.75
eta    = (1-alphha)/(1 - alphha*delta/(1/betta - 1 + delta))/l_ss^(1+varphi);

model;
[name='Labour supply and demand']
eta*l^varphi = (1/c)*(1-alphha)*y/l;

// A unit of capital costs 1/zeta units of output
[name='Consumption Euler equation']
(1/zeta)*(1/c) = betta*(1/c(+1))*(alphha*y(+1)/k(+1) + (1-delta)/zeta(+1));

[name='Production']
y = A*k^alphha*l^(1-alphha);

[name='Resource constraint']
y = c + i;

[name='Law of motion of capital']
k(+1) = (1-delta)*k + zeta*i;

[name='Neutral technology']
log(A) = rho*log(A(-1)) + EPS_A;

[name='Investment-specific technology']
log(zeta) = tau*log(zeta(-1)) + EPS_ZETA;
end;

steady_state_model;
A = 1;
zeta = 1;
l = l_ss;
k = l*(alphha/(1/betta - 1 + delta))^(1/(1-alphha));
y = k^alphha*l^(1-alphha);
i = delta*k;
c = y - i;
end;

steady;
check;

shocks;
var EPS_A; stderr 0.01;     // one percent
var EPS_ZETA; stderr 0.01;
end;

// loglinear: the results are log deviations from steady state
stoch_simul(order=1,loglinear,irf=40,nograph);
