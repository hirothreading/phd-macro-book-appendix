// Optimal monetary policy after a cost-push shock, when the steady state is efficient.
//
// One file for the two problems of the central bank. The macro variable COMMITMENT chooses:
//     dynare nk_optimal_policy -DCOMMITMENT=0      discretion: it chooses again in every period
//     dynare nk_optimal_policy -DCOMMITMENT=1      commitment: it chooses the whole plan in period 0
// The macro variable RHO_U is the persistence of the cost-push shock.
//
// The model block has only the constraints of the central bank. Dynare derives the optimality
// conditions from them and from the loss function. All variables are in percent.

@#ifndef COMMITMENT
    @#define COMMITMENT = 1
@#endif
@#ifndef RHO_U
    @#define RHO_U = 0
@#endif

// DECLARE VARIABLES
var
x           $x$                 (long_name='Gap between output and its efficient level')
pi          $\pi$               (long_name='Inflation')
u           $u$                 (long_name='Cost-push shock')
;

// EXOGENOUS SHOCKS
varexo
eps_u       ${\epsilon_{u}}$    (long_name='Innovation to the cost-push shock')
;

// PARAMETERS
parameters
betta       $\beta$             (long_name='Discount factor')
sigma       $\sigma$            (long_name='Relative risk aversion')
varphi      $\varphi$           (long_name='Inverse Frisch elasticity')
alphha      $\alpha$            (long_name='One minus the elasticity of output to labour')
epsilon     $\epsilon$          (long_name='Elasticity of substitution between goods')
phi         $\phi$              (long_name='Probability that a price cannot change')
rho_u       ${\rho_{u}}$        (long_name='Persistence of the cost-push shock')
kappa       $\kappa$            (long_name='Slope of the Phillips curve')
vartheta    $\vartheta$         (long_name='Weight of the output gap in the loss function')
;

// PARAMETERISE
betta    = 0.99;
sigma    = 1;
varphi   = 5;
alphha   = 0.25;
epsilon  = 9;
phi      = 0.75;
rho_u    = @{RHO_U};
kappa    = (1-phi)*(1-betta*phi)/phi*(1-alphha)/(1-alphha+alphha*epsilon)
           *(sigma+(varphi+alphha)/(1-alphha));
vartheta = kappa/epsilon;

// DECLARE THE CONSTRAINTS
model(linear);
[name='New Keynesian Phillips curve']
pi = betta*pi(+1) + kappa*x + u;

[name='Cost-push shock']
u = rho_u*u(-1) + eps_u;
end;

// DECLARE SHOCKS
shocks;
var eps_u; stderr 1;
end;

// THE LOSS IN ONE PERIOD
planner_objective 0.5*(pi^2 + vartheta*x^2);

// SOLVE (remove nograph to see Dynare's own plots)
@#if COMMITMENT
ramsey_model(planner_discount=betta);
steady;
check;
stoch_simul(order=1,irf=13,nograph);
@#else
// The default tolerance of the iterations, 1e-7, would limit the precision of the solution.
discretionary_policy(planner_discount=betta,instruments=(x),discretionary_tol=1e-14,
                     order=1,irf=13,nograph);
@#endif
