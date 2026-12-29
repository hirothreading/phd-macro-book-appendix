% Solve the New Keynesian model with Calvo pricing in Dynare, under each of its two monetary
% policy rules, and write the impulse responses to results/. Run this script from its own folder,
% with Dynare on the MATLAB path.
%
%   results/money_rule_productivity_irfs.csv    money growth rule, productivity shock
%   results/money_rule_monetary_irfs.csv        money growth rule, money supply shock
%   results/taylor_rule_productivity_irfs.csv   Taylor rule, productivity shock
%   results/taylor_rule_monetary_irfs.csv       Taylor rule, monetary policy shock
%
% Each shock is one standard deviation. Quantities and prices are in percent deviations from
% steady state; interest rates and inflation are in percentage points per quarter.

if ~isfolder('results')
    mkdir('results');
end

dynare nk_calvo -DTAYLOR_RULE=0   % clears the workspace
write_irfs(M_, oo_, options_, 'eps_a', 'money_rule_productivity_irfs.csv');
write_irfs(M_, oo_, options_, 'eps_m', 'money_rule_monetary_irfs.csv');

dynare nk_calvo -DTAYLOR_RULE=1   % clears the workspace
write_irfs(M_, oo_, options_, 'eps_a', 'taylor_rule_productivity_irfs.csv');
write_irfs(M_, oo_, options_, 'eps_i', 'taylor_rule_monetary_irfs.csv');


function write_irfs(M_, oo_, options_, shock, file)
    % One row per quarter; period 0 is the quarter of the shock.
    response = @(name) oo_.irfs.([name '_' shock])';                 % in the model's units
    steady_state = @(name) oo_.steady_state(strcmp(M_.endo_names, name));
    percent = @(name) 100*response(name)/steady_state(name);

    irfs = table((0:options_.irf-1)', 'VariableNames', {'period'});
    for name = {'A', 'Y', 'Y_f', 'N', 'mc', 'm'}
        irfs.(name{1}) = percent(name{1});
    end
    for name = {'y_gap', 'pi', 'i', 'r'}   % the gap is a log difference, the others are rates
        irfs.(name{1}) = 100*response(name{1});
    end

    % The price level and nominal money are not stationary, so they are not in the model:
    % ln P is the sum of past inflation, and M = mP.
    irfs.P = cumsum(irfs.pi/(1 + steady_state('pi')));
    irfs.M = irfs.m + irfs.P;

    % Rounding makes responses that are zero in theory exactly zero (+ 0 turns -0 into 0).
    irfs{:, 2:end} = round(irfs{:, 2:end}, 10) + 0;
    writetable(irfs, fullfile('results', file));
end
