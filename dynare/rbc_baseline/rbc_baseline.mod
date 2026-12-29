// The RBC Model

// DECLARE VARIABLES
// in percentage deviations from steady state
var
Y           $\hat{Y}$                 (long_name='Output')
C           $\hat{C}$                 (long_name='Consumption')
N           $\hat{N}$                 (long_name='Hours Worked')
I           $\hat{I}$                 (long_name='Investment')
K           $\hat{K}$                 (long_name='Capital')
R           $\hat{R}$                 (long_name='Interest Rate')
// TECHNOLOGY
A           $\hat{A}$                 (long_name='TFP')
;
// EXOGENOUS SHOCKS
varexo
EPS_A       $\varepsilon^a$     (long_name='TFP Shock')
;

// PARAMETERS
parameters
betta        $\beta$            (long_name='Discount factor')
alphha       $\alpha$           (long_name='Capital share')
delta        $\delta$           (long_name='Depreciation rate')
sigma        $\sigma$           (long_name='Risk aversion')
rho          $\rho$             (long_name='TFP persistence')
;
// PARAMETERISE
betta = 0.985;
alphha = 0.3;
delta = 0.015;
sigma = 4;
rho = 0.85;

// DECLARE MODEL
model(linear);
[name='Economy resource constraint']
Y = (1 - alphha*delta/(betta^(-1) + delta - 1))*C + (alphha*delta/(betta^(-1) + delta - 1))*I;

[name='Production']
Y = A + alphha*K(-1) + (1-alphha)*N;

[name='Law of motion of capital']
K = delta*I + (1-delta)*K(-1);

[name='Interest rate']
R = (1 - betta*(1-delta))*(Y - K(-1));

[name='Consumption Euler equation']
C = C(+1) - 1/sigma*R(+1);

[name='Labour supply']
N = Y - sigma*C;

// The shock has a standard deviation of 0.3 percent
[name='TFP process']
A = rho*A(-1) + 0.3*EPS_A;

end;

steady;
check;
model_diagnostics;

// DECLARE SHOCKS
shocks;
var EPS_A = 1;
end;

// SOLVE AND SIMULATE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=40,periods=200,nograph);
