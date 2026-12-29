% Solve the financial accelerator model with Dynare, with and without the accelerator, and write
% the impulse responses to results/. Run this script from its own folder, with Dynare on the
% MATLAB path.
%
%   results/<shock>_accelerator_irfs.csv      upsilon = 0.2
%   results/<shock>_no_accelerator_irfs.csv   upsilon = 0
%
% <shock> is monetary_policy, productivity_permanent (rho_a = 1), productivity_persistent
% (rho_a = 0.95), government_spending or net_worth. The responses are in percent. Interest rates,
% the return on capital, the premium and inflation are annual rates in percentage points.

dynare bgg_accelerator   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

cases = {'accelerator', 0.2; 'no_accelerator', 0};
for n = 1:size(cases, 1)
    [name, upsilon] = cases{n, :};
    set_param_value('upsilon', upsilon);

    set_param_value('rho_a', 1);
    [info, oo_, options_, M_] = stoch_simul(M_, options_, oo_, var_list_);
    assert(info(1) == 0, 'Dynare could not solve the model with rho_a = 1: %s.', name);
    write_irfs(M_, oo_, options_, 'eps_r', ['monetary_policy_' name '_irfs.csv']);
    write_irfs(M_, oo_, options_, 'eps_a', ['productivity_permanent_' name '_irfs.csv']);
    write_irfs(M_, oo_, options_, 'eps_g', ['government_spending_' name '_irfs.csv']);
    write_irfs(M_, oo_, options_, 'eps_n', ['net_worth_' name '_irfs.csv']);

    set_param_value('rho_a', 0.95);
    [info, oo_, options_, M_] = stoch_simul(M_, options_, oo_, var_list_);
    assert(info(1) == 0, 'Dynare could not solve the model with rho_a = 0.95: %s.', name);
    write_irfs(M_, oo_, options_, 'eps_a', ['productivity_persistent_' name '_irfs.csv']);
end


function write_irfs(M_, oo_, options_, shock, file)
    % One row per quarter; period 0 is the quarter of the shock.
    irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
    for k = 1:M_.orig_endo_nbr
        name = M_.endo_names{k};
        irfs.(name) = oo_.irfs.([name '_' shock])';
    end
    for rate = {'r', 'r_n', 'r_k', 'premium', 'pi'}
        irfs.(rate{1}) = 4*irfs.(rate{1});
    end

    % Dynare reports capital at the end of the period. The book's K_t is the stock that
    % produces in t.
    irfs.K = [0; irfs.K(1:end-1)];

    % Rounding makes responses that are zero in theory exactly zero (+ 0 turns -0 into 0).
    irfs{:, 2:end} = round(irfs{:, 2:end}, 12) + 0;
    writetable(irfs, fullfile('results', file));
end
