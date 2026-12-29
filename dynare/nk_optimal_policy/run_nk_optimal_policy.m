% Solve for optimal monetary policy after a cost-push shock with Dynare, under discretion and
% under commitment, and write the impulse responses to results/. Run this script from its own
% folder, with Dynare on the MATLAB path.
%
%   results/discretion_transitory_irfs.csv   discretion, rho_u = 0
%   results/discretion_persistent_irfs.csv   discretion, rho_u = 0.8
%   results/commitment_transitory_irfs.csv   commitment, rho_u = 0
%   results/commitment_persistent_irfs.csv   commitment, rho_u = 0.8
%
% The shock is one percent. The responses are in percent, and inflation is per quarter.

if ~isfolder('results')
    mkdir('results');
end

% Every call of dynare clears the workspace.
dynare nk_optimal_policy -DCOMMITMENT=0 -DRHO_U=0
write_irfs(oo_, options_, 'discretion_transitory_irfs.csv');

dynare nk_optimal_policy -DCOMMITMENT=0 -DRHO_U=0.8
write_irfs(oo_, options_, 'discretion_persistent_irfs.csv');

dynare nk_optimal_policy -DCOMMITMENT=1 -DRHO_U=0
write_irfs(oo_, options_, 'commitment_transitory_irfs.csv');

dynare nk_optimal_policy -DCOMMITMENT=1 -DRHO_U=0.8
write_irfs(oo_, options_, 'commitment_persistent_irfs.csv');


function write_irfs(oo_, options_, file)
    % One row per quarter; period 0 is the quarter of the shock.
    irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
    for name = {'x', 'pi', 'u'}
        irfs.(name{1}) = oo_.irfs.([name{1} '_eps_u'])';
    end

    % The price level relative to the period before the shock is the sum of inflation since then.
    % Under discretion it does not return to its old level, so it is not in the model.
    irfs.p = cumsum(irfs.pi);

    % Rounding makes responses that are zero in theory exactly zero (+ 0 turns -0 into 0).
    irfs{:, 2:end} = round(irfs{:, 2:end}, 12) + 0;
    writetable(irfs, fullfile('results', file));
end
