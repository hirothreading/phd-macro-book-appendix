// The deterministic growth model in its nonlinear form. Dynare linearises it and finds the saddle
// path: the transition to the steady state from a given capital stock.
//
// The macro variable K_START is that capital stock relative to the steady state:
//     dynare growth_deterministic -DK_START=0.25
//
// Both variables are in levels. Capital K is the stock at the start of the period.

@#ifndef K_START
    @#define K_START = 0.25
@#endif

// DECLARE VARIABLES
var
C           $C$                 (long_name='Consumption')
K           $K$                 (long_name='Capital at the start of the period')
;
predetermined_variables K;

// PARAMETERS
parameters
sigma       $\sigma$            (long_name='Inverse of the intertemporal elasticity of substitution')
betta       $\beta$             (long_name='Discount factor')
delta       $\delta$            (long_name='Depreciation rate')
alphha      $\alpha$            (long_name='Capital share')
;

// PARAMETERISE
sigma  = 1;
betta  = 0.95;
delta  = 0.1;
alphha = 0.33;

// DECLARE MODEL
model;
[name='Euler equation']
C^(-sigma) = betta*C(+1)^(-sigma)*(alphha*K(+1)^(alphha-1) + 1 - delta);

[name='Resource constraint']
K(+1) = K^alphha - C + (1-delta)*K;
end;

// THE STEADY STATE
steady_state_model;
K = ((1/betta - 1 + delta)/alphha)^(1/(alphha-1));
C = K^alphha - delta*K;
end;

steady;
check;
model_diagnostics;

// CAPITAL IN THE FIRST PERIOD, which was set at the end of the period before, period 0
histval;
K(0) = @{K_START}*((1/betta - 1 + delta)/alphha)^(1/(alphha-1));
end;

// SOLVE. The model is in the steady state after the last period, so the horizon has to be long.
// Without the option linear_approximation Dynare solves the nonlinear model.
perfect_foresight_setup(periods=300);
perfect_foresight_solver(linear_approximation);
