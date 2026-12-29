% Solve the New Keynesian model with a lower bound on the interest rate with Dynare's OccBin, for a
% small and a large fall in the efficient real rate, and write the paths to results/. Run this
% script from its own folder, with Dynare on the MATLAB path.
%
%   results/small_fall.csv   the efficient real rate falls by 2 percentage points a year
%   results/large_fall.csv   it falls by 6 percentage points a year
%
% The output gap is in percent. Inflation and the interest rates are in percent a year.

if ~isfolder('results')
    mkdir('results');
end

% Every call of dynare clears the workspace.
dynare nk_elb_occbin -DFALL=2
write_paths(oo_, M_, 'small_fall.csv');

dynare nk_elb_occbin -DFALL=6
write_paths(oo_, M_, 'large_fall.csv');


function write_paths(oo_, M_, file)
    simul = oo_.occbin.simul;
    if simul.error_flag ~= 0
        error('OccBin did not find a solution (error flag %d).', simul.error_flag);
    end

    % One row per quarter; period 0 is the quarter of the shock (Dynare's period 1).
    n_periods = size(simul.piecewise, 1);
    paths = table((0:n_periods-1)', 'VariableNames', {'period'});
    for name = {'x', 'pi', 'i', 'i_n', 'r_e'}
        scale = 400;
        if strcmp(name{1}, 'x')
            scale = 100;
        end
        paths.(name{1}) = scale * simul.piecewise(:, strcmp(M_.endo_names, name{1}));
    end
    paths.x_linear = 100 * simul.linear(:, strcmp(M_.endo_names, 'x'));
    paths.pi_linear = 400 * simul.linear(:, strcmp(M_.endo_names, 'pi'));
    paths.i_linear = 400 * simul.linear(:, strcmp(M_.endo_names, 'i'));

    % Rounding makes values that are zero in theory exactly zero (+ 0 turns -0 into 0).
    paths{:, 2:end} = round(paths{:, 2:end}, 12) + 0;

    % The regime in each quarter, as expected when the shock arrives: 1 if the bound binds. The
    % history lists the regimes and the period in which each starts.
    history = simul.regime_history(1);
    paths.bound = zeros(n_periods, 1);
    for k = 1:numel(history.regime)
        paths.bound(history.regimestart(k):end) = history.regime(k);
    end
    writetable(paths, fullfile('results', file));
end
