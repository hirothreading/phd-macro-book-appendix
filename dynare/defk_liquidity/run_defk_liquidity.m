% Solve the liquidity model of Del Negro, Eggertsson, Ferrero and Kiyotaki (2017) with Dynare and
% write the numbers behind its figures to results/. Run this script from its own folder, with
% Dynare on the MATLAB path.
%
%   results/steady_state.csv              the steady state, in levels
%   results/baseline.csv                  the responses to the liquidity shock
%   results/no_purchases.csv              ... if the government buys no equity
%   results/long_crisis.csv               ... to a more persistent shock
%   results/long_crisis_no_purchases.csv  ... and without purchases
%   results/no_bound.csv                  ... if the nominal interest rate can be negative
%   results/no_bound_no_purchases.csv     ... and without purchases
%   results/flexible_no_purchases.csv     ... and with flexible prices and wages
%
% README.md gives the units.

dynare defk_liquidity noclearall   % solves the baseline
assert(oo_.deterministic_simulation.status, 'No solution for the baseline.');

if ~isfolder('results')
    mkdir('results');
end

writetable(table(M_.endo_names, oo_.steady_state, 'VariableNames', {'variable', 'value'}), ...
           fullfile('results', 'steady_state.csv'));

no_purchases = {'psi_k', 0};
long_crisis = {'rho_phi', 0.9844};
no_bound = {'R_min', 0};
flexible = {'zeta_p', 0, 'zeta_w', 0};

write_responses(M_, options_, oo_, {}, 'baseline.csv');
write_responses(M_, options_, oo_, no_purchases, 'no_purchases.csv');
write_responses(M_, options_, oo_, long_crisis, 'long_crisis.csv');
write_responses(M_, options_, oo_, [long_crisis, no_purchases], 'long_crisis_no_purchases.csv');
write_responses(M_, options_, oo_, no_bound, 'no_bound.csv');
write_responses(M_, options_, oo_, [no_bound, no_purchases], 'no_bound_no_purchases.csv');
write_responses(M_, options_, oo_, [no_bound, no_purchases, flexible], ...
                'flexible_no_purchases.csv');


function write_responses(M_, options_, oo_, changes, file)
    % Solve the model with some parameters changed, given as {name, value, ...}, and write one
    % row per quarter. Quarter 0 is the quarter of the shock.
    for i = 1:2:numel(changes)
        M_.params(strcmp(M_.param_names, changes{i})) = changes{i+1};
    end
    [oo_.steady_state, M_.params] = evaluate_steady_state(oo_.steady_state, ...
        [oo_.exo_steady_state; oo_.exo_det_steady_state], M_, options_, true);
    oo_ = perfect_foresight_setup(M_, options_, oo_);
    oo_ = perfect_foresight_solver(M_, options_, oo_);
    assert(oo_.deterministic_simulation.status, ['No solution for ' file '.']);

    index = @(name) strcmp(M_.endo_names, name);
    level = @(name) oo_.endo_simul(index(name), :)';     % the first element is the steady state
    steady_state = @(name) oo_.steady_state(index(name));

    % The solution assumes that the financing constraint always binds.
    assert(all(level('q') > level('p_I')), ['The constraint is slack in ' file '.']);

    now = 2:42;
    next = now + 1;
    pick = @(x, periods) x(periods);
    percent = @(name) 100*log(pick(level(name), now)/steady_state(name));
    annual = @(rate) 400*(rate - 1);

    responses = table((now - 2)', 'VariableNames', {'quarter'});
    for name = {'Y', 'C', 'I', 'H', 'w', 'q'}
        responses.(name{1}) = percent(name{1});
    end
    responses.Pi = annual(pick(level('Pi'), now));
    responses.R = annual(pick(level('R'), now));
    responses.real_rate = annual(pick(level('R'), now)./pick(level('Pi'), next));
    responses.convenience_yield = 40000*(pick(level('Lambda'), next) - steady_state('Lambda'));

    % The nominal value P*q*K of the capital that exists at the start of the quarter.
    price_level = cumprod(level('Pi'));
    nominal_value = price_level(now).*pick(level('q'), now).*pick(level('K'), now - 1);
    responses.value_of_capital = 100*log(nominal_value/(steady_state('q')*steady_state('K')));

    annual_output = 4*steady_state('Y');
    responses.purchases = 100*pick(level('q'), now).*pick(level('N_g'), now)/annual_output;
    responses.phi = pick(level('phi'), now);

    responses{:, 2:end} = round(responses{:, 2:end}, 10) + 0;   % + 0 turns -0 into 0
    writetable(responses, fullfile('results', file));
end
