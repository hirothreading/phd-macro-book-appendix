% Solve the RBC model with neutral and investment-specific technology shocks with Dynare and
% write the responses to a one percent shock to each to results/. Run this script from its
% own folder, with Dynare on the MATLAB path.
%
%   results/irfs_neutral.csv               shock to A
%   results/irfs_investment_specific.csv   shock to zeta
%
% All variables are in percent deviations from steady state.

dynare rbc_investment_shocks   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

write_irfs(M_, oo_, options_, 'EPS_A', 'irfs_neutral.csv');
write_irfs(M_, oo_, options_, 'EPS_ZETA', 'irfs_investment_specific.csv');


function write_irfs(M_, oo_, options_, shock, file)
    % One row per quarter; period 0 is the quarter of the shock.
    irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
    for j = 1:M_.orig_endo_nbr
        name = M_.endo_names{j};
        irfs.(name) = zeros(options_.irf, 1);
        response = [name '_' shock];
        if isfield(oo_.irfs, response)      % Dynare leaves out responses that are zero
            irfs.(name) = 100 * oo_.irfs.(response)';
        end
    end
    % Dynare reports capital at the end of the period. The book's k_t is capital at the start.
    irfs.k = [0; irfs.k(1:end-1)];
    writetable(irfs, fullfile('results', file));
end
