// The RBC model with log utility in consumption and leisure, ln(C) + theta*ln(1-N).
// All variables are in logs, so exp(Y) is output and Dynare's results are log deviations
// from steady state. K is capital at the end of the period.

var
Y           $Y$                 (long_name='Output')
C           $C$                 (long_name='Consumption')
I           $I$                 (long_name='Investment')
N           $N$                 (long_name='Hours')
PROD        $Y/N$               (long_name='Productivity')
W           $w$                 (long_name='Wage')
RF          $R^f$               (long_name='Interest Rate')   // from period t to t+1
A           $A$                 (long_name='TFP')
K           $K$                 (long_name='Capital')
;

varexo
EPS_A       $\varepsilon^a$     (long_name='TFP Shock')
;

parameters
betta        $\beta$            (long_name='Discount factor')
alphha       $\alpha$           (long_name='Capital share')
delta        $\delta$           (long_name='Depreciation rate')
rho          $\rho$             (long_name='TFP persistence')
sigma_a      $\sigma_a$         (long_name='Standard deviation of the TFP shock')
N_ss         $\bar{N}$          (long_name='Steady-state hours')
theta        $\theta$           (long_name='Weight on leisure')
;

// Calibration of Sims (2017)
alphha = 0.33;
betta = 0.99;
delta = 0.02;
rho = 0.974;
sigma_a = 0.009;
N_ss = 0.33;
// The labour supply condition in steady state gives theta, about 1.74
theta = (1-alphha)*(1-N_ss)/N_ss/(1 - alphha*delta/(betta^(-1) + delta - 1));

model;
[name='Consumption Euler equation for capital']
1/exp(C) = betta*(1/exp(C(+1)))*(alphha*exp(Y(+1))/exp(K) + 1 - delta);

[name='Labour supply']
theta/(1 - exp(N)) = exp(W)/exp(C);

[name='Law of motion of capital']
exp(K) = exp(I) + (1-delta)*exp(K(-1));

[name='Production']
exp(Y) = exp(A)*exp(K(-1))^alphha*exp(N)^(1-alphha);

[name='Economy resource constraint']
exp(Y) = exp(C) + exp(I);

[name='Consumption Euler equation for a riskless bond']
1/exp(C) = betta*(1/exp(C(+1)))*exp(RF);

[name='Labour demand']
exp(W) = (1-alphha)*exp(Y)/exp(N);

[name='Labour productivity']
exp(PROD) = exp(Y)/exp(N);

[name='TFP process']
A = rho*A(-1) + sigma_a*EPS_A;
end;

steady_state_model;
YK = (betta^(-1) + delta - 1)/alphha;      // output-capital ratio
A = 0;
N = log(N_ss);
K = log(N_ss*YK^(-1/(1-alphha)));
Y = log(YK) + K;
C = log(1 - delta/YK) + Y;
I = log(delta) + K;
PROD = Y - N;
W = log(1-alphha) + PROD;
RF = -log(betta);
end;

steady;
check;

shocks;
var EPS_A = 1;
end;

// Theoretical moments of HP-filtered variables: no simulation, so no random seed
stoch_simul(order=1,irf=0,periods=0,hp_filter=1600,ar=4,nograph);
