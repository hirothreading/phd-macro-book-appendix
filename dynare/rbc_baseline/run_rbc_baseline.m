% Solve the baseline RBC model with Dynare and write the numbers behind its figures to results/.
% Run this script from its own folder, with Dynare on the MATLAB path.
%
%   results/irfs.csv                 responses to a one-standard-deviation TFP shock
%   results/simulation.csv           200 simulated quarters
%   results/simulation_iid_tfp.csv   the same shocks when rho = 0
%
% All variables are in percent deviations from steady state, as in the .mod file.

dynare rbc_baseline   % clears the workspace and sets the random seed to Dynare's default

if ~isfolder('results')
    mkdir('results');
end

% Impulse responses: period 0 is the quarter of the shock.
irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
for i = 1:M_.endo_nbr
    name = M_.endo_names{i};
    irfs.(name) = oo_.irfs.([name '_EPS_A'])';
end
writetable(irfs, fullfile('results', 'irfs.csv'));

write_simulation(M_, oo_, 'simulation.csv');

% The same model and the same random draws with technology shocks that are not persistent.
set_param_value('rho', 0);
set_dynare_seed('default');
[info, oo_, options_, M_] = stoch_simul(M_, options_, oo_, var_list_);
assert(info(1) == 0, 'Dynare could not solve the model with rho = 0.');
write_simulation(M_, oo_, 'simulation_iid_tfp.csv');


function write_simulation(M_, oo_, file)
    % One row per simulated quarter: the variables, then the shock in standard deviations.
    simulation = array2table(oo_.endo_simul', 'VariableNames', M_.endo_names');
    simulation.EPS_A = oo_.exo_simul(1:height(simulation), strcmp(M_.exo_names, 'EPS_A'));
    simulation = addvars(simulation, (1:height(simulation))', 'Before', 1, ...
                         'NewVariableNames', 'period');
    writetable(simulation, fullfile('results', file));
end
