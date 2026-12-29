// New Keynesian model with a lower bound, solved with OccBin.
//     dynare nk_elb_occbin -DFALL=6    fall in r_e, points a year
// In levels, per quarter: a rate of 0.01 is 1 percent.
@#ifndef FALL
    @#define FALL = 6
@#endif

var x pi i  // output gap, inflation, interest rate
    i_n     // notional rate: the rate that the rule asks for
    r_e;    // efficient real rate
varexo eps_e;
parameters betta sigma kappa phi_pi phi_y rho rho_e;
betta  = 0.99;
sigma  = 1;
// Slope of the Phillips curve, 0.172: price stickiness 0.75; the
// factor 2 stands for the other parameters of the baseline.
kappa  = (1-0.75)*(1-0.75*betta)/0.75*2;
phi_pi = 1.5;
phi_y  = 0;
rho    = -log(betta);                 // steady-state real rate
rho_e  = 0.8;                         // persistence of r_e

model(linear);
x   = x(+1) - (i - pi(+1) - r_e)/sigma;
pi  = betta*pi(+1) + kappa*x;
i_n = rho + phi_pi*pi + phi_y*x;
r_e = (1-rho_e)*rho + rho_e*r_e(-1) + eps_e;
// The equation that differs between the regimes is written twice.
// Reference regime, which must hold in the steady state: slack.
[name='interest rate', relax='ELB']
i = i_n;
// Alternative regime: the bound binds.
[name='interest rate', bind='ELB']
i = 0;
end;

// 'bind' is checked where the bound is assumed to be slack,
// 'relax' where it is assumed to bind. There i = 0, so the test
// has to use i_n. The margin of 1e-8 is for rounding errors.
occbin_constraints;
name 'ELB'; bind i_n < -1e-8; relax i_n > 1e-8;
end;

steady;
check;

// A surprise in period 1. Nobody expects further shocks.
shocks(surprise);
var eps_e; periods 1; values (-@{FALL}/400);
end;

// Results in oo_.occbin.simul: piecewise (with the bound), linear
// (without it), regime_history (when each regime starts).
occbin_setup;
occbin_solver(simul_periods=40, simul_check_ahead_periods=200);
