% Solve the extended model of Iacoviello (2005) with Dynare and write the steady state and the
% impulse responses to results/. Run this script from its own folder, with Dynare on the MATLAB
% path.
%
%   results/steady_state.csv        the steady state, in levels
%   results/monetary_irfs.csv       monetary policy shock, 0.29 percent
%   results/productivity_irfs.csv   productivity shock, 2.24 percent
%   results/housing_irfs.csv        housing preference shock, 24.89 percent
%
% The shocks have the size that Iacoviello estimates. The responses are in percent deviations
% from steady state. For the gross rates R and pi these are percentage points per quarter.

dynare iacoviello_full   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

writetable(table(M_.endo_names, oo_.steady_state, 'VariableNames', {'variable', 'value'}), ...
           fullfile('results', 'steady_state.csv'));
write_irfs(M_, oo_, options_, 'eps_R', 'monetary_irfs.csv');
write_irfs(M_, oo_, options_, 'eps_A', 'productivity_irfs.csv');
write_irfs(M_, oo_, options_, 'eps_j', 'housing_irfs.csv');


function write_irfs(M_, oo_, options_, shock, file)
    % One row per quarter; period 0 is the quarter of the shock.
    irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
    for k = 1:M_.orig_endo_nbr
        name = M_.endo_names{k};
        if startsWith(name, 'xi_')      % adjustment costs are zero in steady state and to first order
            continue
        end
        irfs.(name) = zeros(options_.irf, 1);
        response = [name '_' shock];
        if isfield(oo_.irfs, response)      % Dynare leaves out responses that are zero
            irfs.(name) = 100*oo_.irfs.(response)'/oo_.steady_state(k);
        end
    end
    % Rounding makes responses that are zero in theory exactly zero (+ 0 turns -0 into 0).
    irfs{:, 2:end} = round(irfs{:, 2:end}, 10) + 0;
    writetable(irfs, fullfile('results', file));
end
