% Solve the RBC model with habits and investment adjustment costs with Dynare and write the
% responses to a one percent technology shock to results/. Run this script from its own
% folder, with Dynare on the MATLAB path.
%
%   results/irfs_no_habits.csv                 gamma = 0,    kappa = 0
%   results/irfs_habits.csv                    gamma = 0.95, kappa = 0
%   results/irfs_habits_adjustment_costs.csv   gamma = 0.95, kappa = 5.74
%
% All variables are in percent deviations from steady state.

dynare rbc_habits   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

cases = {'no_habits', 0, 0; 'habits', 0.95, 0; 'habits_adjustment_costs', 0.95, 5.74};
for n = 1:size(cases, 1)
    [name, gam, kappa] = cases{n, :};
    set_param_value('gam', gam);
    set_param_value('kappa', kappa);
    [info, oo_, options_, M_] = stoch_simul(M_, options_, oo_, var_list_);
    assert(info(1) == 0, 'Dynare could not solve the model for the case %s.', name);
    write_irfs(M_, oo_, options_, ['irfs_' name '.csv']);
end


function write_irfs(M_, oo_, options_, file)
    % One row per quarter; period 0 is the quarter of the shock.
    irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
    for j = 1:M_.orig_endo_nbr
        name = M_.endo_names{j};
        irfs.(name) = 100 * oo_.irfs.([name '_EPS_A'])';
    end
    % Dynare reports capital at the end of the period. The book's k_t is capital at the start.
    irfs.k = [0; irfs.k(1:end-1)];
    writetable(irfs, fullfile('results', file));
end
