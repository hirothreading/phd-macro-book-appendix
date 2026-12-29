% Solve the stochastic growth model with Dynare and write the responses to a one percent
% technology shock to results/. Run this script from its own folder, with Dynare on the MATLAB
% path.
%
%   results/irfs.csv   consumption, capital and TFP over periods 0 to 20
%
% All variables are in percent deviations from steady state.

dynare growth_stochastic   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

% One row per period; period 0 is the period of the shock.
irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
for i = 1:M_.orig_endo_nbr
    name = M_.endo_names{i};
    irfs.(name) = 100*oo_.irfs.([name '_epsilon'])'/oo_.steady_state(i);
end
% Dynare reports capital at the end of the period. The book's K_t is capital at the start.
irfs.K = [0; irfs.K(1:end-1)];
writetable(irfs, fullfile('results', 'irfs.csv'));
