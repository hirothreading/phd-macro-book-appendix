% Solve the New Keynesian model with sticky prices and wages with Dynare and write the impulse
% responses and the welfare losses to results/. Run this script from its own folder, with Dynare
% on the MATLAB path.
%
%   results/<shock>_both_sticky_irfs.csv          prices and wages sticky
%   results/<shock>_only_prices_sticky_irfs.csv   only prices sticky
%   results/<shock>_only_wages_sticky_irfs.csv    only wages sticky
%   results/welfare_losses.csv                    four monetary policies, technology shocks only
%
% <shock> is technology (one percent) or interest_rate (0.25 percentage points). The responses are
% in percent. Inflation and interest rates are quarterly rates, in percentage points.

if ~isfolder('results')
    mkdir('results');
end

% Every call of dynare clears the workspace, so each case writes its results before the next.
dynare nk_sticky_wages -DSTICKY_PRICES=1 -DSTICKY_WAGES=0
write_irfs(M_, oo_, options_, 'eps_a', 'technology_only_prices_sticky_irfs.csv');
write_irfs(M_, oo_, options_, 'eps_i', 'interest_rate_only_prices_sticky_irfs.csv');

dynare nk_sticky_wages -DSTICKY_PRICES=0 -DSTICKY_WAGES=1
write_irfs(M_, oo_, options_, 'eps_a', 'technology_only_wages_sticky_irfs.csv');
write_irfs(M_, oo_, options_, 'eps_i', 'interest_rate_only_wages_sticky_irfs.csv');

dynare nk_sticky_wages -DSTICKY_PRICES=1 -DSTICKY_WAGES=1
write_irfs(M_, oo_, options_, 'eps_a', 'technology_both_sticky_irfs.csv');
write_irfs(M_, oo_, options_, 'eps_i', 'interest_rate_both_sticky_irfs.csv');

% The welfare losses are for technology shocks only, so the interest rate rule is solved again
% without the interest rate shock.
M_.Sigma_e(strcmp(M_.exo_names, 'eps_i'), :) = 0;
M_.Sigma_e(:, strcmp(M_.exo_names, 'eps_i')) = 0;
[info, oo_, options_, M_] = stoch_simul(M_, options_, oo_, var_list_);
assert(info(1) == 0, 'Dynare could not solve the model without the interest rate shock.');
write_loss(M_, oo_, 'taylor_rule', 'overwrite');

dynare nk_sticky_wages -DPOLICY=1
write_loss(M_, oo_, 'price_inflation_targeting', 'append');

dynare nk_sticky_wages -DPOLICY=2
write_loss(M_, oo_, 'wage_inflation_targeting', 'append');

dynare nk_sticky_wages -DPOLICY=3
write_loss(M_, oo_, 'gap_targeting', 'append');


function write_irfs(M_, oo_, options_, shock, file)
    % One row per quarter; period 0 is the quarter of the shock.
    irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
    for k = 1:M_.orig_endo_nbr
        name = M_.endo_names{k};
        irfs.(name) = oo_.irfs.([name '_' shock])';
    end
    % Rounding makes responses that are zero in theory exactly zero (+ 0 turns -0 into 0).
    irfs{:, 2:end} = round(irfs{:, 2:end}, 12) + 0;
    writetable(irfs, fullfile('results', file));
end


function write_loss(M_, oo_, policy, mode)
    % The expected loss in a single period, from Dynare's theoretical variances. The variables
    % are in percent, so the loss is divided by 100^2 to be in squared log points.
    parameter = @(name) M_.params(strcmp(M_.param_names, name));
    variance = @(name) oo_.var(strcmp(M_.endo_names, name), strcmp(M_.endo_names, name));
    kappa = (parameter('sigma') + parameter('varphi'))*parameter('lambda_p');
    weight_y_gap = kappa/parameter('epsilon_p');
    weight_pi_w = parameter('lambda_p')/parameter('lambda_w') ...
                  *parameter('epsilon_w')/parameter('epsilon_p');

    row = table({policy}, variance('y_gap'), variance('pi'), variance('pi_w'), ...
                'VariableNames', {'policy', 'var_y_gap', 'var_pi', 'var_pi_w'});
    row.loss = (weight_y_gap*row.var_y_gap + row.var_pi + weight_pi_w*row.var_pi_w)/2/100^2;
    writetable(row, fullfile('results', 'welfare_losses.csv'), 'WriteMode', mode);
end
