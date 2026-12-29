// The stochastic growth model in its nonlinear form. Dynare linearises it.
//
// All variables are in levels. Capital K is the stock at the start of the period.

// DECLARE VARIABLES
var
C           $C$                 (long_name='Consumption')
K           $K$                 (long_name='Capital at the start of the period')
A           $A$                 (long_name='TFP')
;
predetermined_variables K;

// EXOGENOUS SHOCKS
varexo
epsilon     $\epsilon$          (long_name='TFP shock')
;

// PARAMETERS
parameters
sigma       $\sigma$            (long_name='Inverse of the intertemporal elasticity of substitution')
betta       $\beta$             (long_name='Discount factor')
delta       $\delta$            (long_name='Depreciation rate')
alphha      $\alpha$            (long_name='Capital share')
rho         $\rho$              (long_name='Persistence of TFP')
;

// PARAMETERISE
sigma  = 1;
betta  = 0.95;
delta  = 0.1;
alphha = 0.33;
rho    = 0.95;

// DECLARE MODEL
model;
[name='Euler equation']
C^(-sigma) = betta*C(+1)^(-sigma)*(alphha*A(+1)*K(+1)^(alphha-1) + 1 - delta);

[name='Resource constraint']
K(+1) = A*K^alphha - C + (1-delta)*K;

[name='TFP']
log(A) = rho*log(A(-1)) + epsilon;
end;

// THE STEADY STATE
steady_state_model;
A = 1;
K = ((1/betta - 1 + delta)/alphha)^(1/(alphha-1));
C = K^alphha - delta*K;
end;

steady;
check;
model_diagnostics;

// DECLARE SHOCKS
shocks;
var epsilon; stderr 0.01;       // one percent
end;

// SOLVE (remove nograph to see Dynare's own plots)
stoch_simul(order=1,irf=21,nograph);
