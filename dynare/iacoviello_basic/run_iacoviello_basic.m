% Solve the basic model of Iacoviello (2005) with Dynare and write the responses to a monetary
% policy shock of 0.29 percentage points to results/. Run this script from its own folder, with
% Dynare on the MATLAB path.
%
%   results/monetary_irfs.csv   all variables, and cumulative output, over quarters 0 to 40
%
% The responses are in percent deviations from steady state. For the gross rates R and pi these
% are percentage points per quarter.

dynare iacoviello_basic   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

% One row per quarter; quarter 0 is the quarter of the shock.
irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
for i = 1:M_.orig_endo_nbr
    name = M_.endo_names{i};
    if strcmp(name, 'v_p')      % price dispersion does not move to first order
        continue
    end
    irfs.(name) = 100*oo_.irfs.([name '_eps_R'])'/oo_.steady_state(i);
end
irfs.Y_cumulative = cumsum(irfs.Y);
writetable(irfs, fullfile('results', 'monetary_irfs.csv'));
