% Solve the simple model of Kiyotaki and Moore (1997) with Dynare and write the responses to a
% productivity shock of 0.0001 percent that lasts for one period to results/. Run this script
% from its own folder, with Dynare on the MATLAB path.
%
%   results/irfs.csv   all variables over periods 0 to 12
%
% All variables are in percent deviations from steady state.

dynare kiyotaki_moore   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

% One row per period; period 0 is the period of the shock.
irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
for i = 1:M_.orig_endo_nbr
    name = M_.endo_names{i};
    irfs.(name) = 100*oo_.irfs.([name '_epsilon'])'/oo_.steady_state(i);
end
writetable(irfs, fullfile('results', 'irfs.csv'));
