% Find the linearised saddle path of the deterministic growth model with Dynare and write it to
% results/. Run this script from its own folder, with Dynare on the MATLAB path.
%
%   results/saddle_path_from_below.csv   from 0.25 times the steady-state capital stock
%   results/saddle_path_from_above.csv   from 1.75 times the steady-state capital stock
%
% Capital at the start of the period and consumption are in levels.

if ~isfolder('results')
    mkdir('results');
end

dynare growth_deterministic -DK_START=0.25   % clears the workspace
write_path(M_, oo_, 'saddle_path_from_below.csv');

dynare growth_deterministic -DK_START=1.75   % clears the workspace
write_path(M_, oo_, 'saddle_path_from_above.csv');


function write_path(M_, oo_, file)
    % One row for each of the periods 0 to 40. The first column of endo_simul is the initial
    % condition, and Dynare reports capital at the end of the period. The capital stock at the
    % start of a period is therefore one column before the consumption of the period.
    assert(oo_.deterministic_simulation.status, 'Dynare did not find the saddle path.');
    path = @(name) oo_.endo_simul(strcmp(M_.endo_names, name), :)';
    C = path('C');
    K = path('K');
    period = (0:40)';
    writetable(table(period, K(period+1), C(period+2), 'VariableNames', {'period', 'K', 'C'}), ...
               fullfile('results', file));
end
