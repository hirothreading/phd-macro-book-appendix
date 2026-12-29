% Estimate the model of Smets and Wouters (2007) with Dynare and write the results
% to results/. Run this script from its own folder, with Dynare on the MATLAB path, after
% us_data.jl has written data/us_data.csv.
%
%   results/posterior.csv                 mode, mean, percentiles and convergence, by parameter
%   results/mh_chains.csv                 draws and acceptance rate of each chain
%   results/mode_irfs.csv                 impulse responses at the posterior mode
%   results/posterior_irfs.csv            mean, 10th and 90th percentile over posterior draws
%   results/variance_decomposition.csv    forecast error variance shares at the mode, percent
%   results/gdp_growth_decomposition.csv  shock contributions to GDP growth at the mode
%
% Shocks have the size of one standard deviation. The variables are in percent, and the rates
% are quarterly.

dynare smets_wouters_2007   % clears the workspace and sets the random seed to Dynare's default

if ~isfolder('results')
    mkdir('results');
end

write_posterior(M_, options_, bayestopt_);
write_irfs(M_, options_, oo_);
write_variance_decomposition(M_, options_, oo_);
write_gdp_growth_decomposition(M_, oo_);


function write_posterior(M_, options_, bayestopt_)
    mode = load([M_.fname '/Output/' M_.fname '_mode.mat'], 'xparam1', 'hh');
    record = load_last_mh_history_file([M_.dname '/metropolis'], M_.fname);
    n_chains = record.Nblck;
    draws = GetAllPosteriorDraws(options_, M_.dname, M_.fname, 'all');
    draws = permute(reshape(draws, [], n_chains, width(draws)), [1 3 2]);   % draw, parameter, chain
    pooled = reshape(permute(draws, [1 3 2]), [], size(draws, 2));

    results = table(erase(string(bayestopt_.name), "stderr "), 'VariableNames', {'parameter'});
    results.mode = mode.xparam1;
    results.std_at_mode = sqrt(diag(inv(mode.hh)));
    results.mean = mean(pooled)';
    results.p05 = quantile(pooled, 0.05)';
    results.p95 = quantile(pooled, 0.95)';
    for k = 1:height(results)
        [results.r_hat(k), results.effective_draws(k)] = convergence(squeeze(draws(:, k, :)));
    end
    writetable(results, fullfile('results', 'posterior.csv'));

    chains = table((1:n_chains)', repmat(record.MhDraws(end, 1), n_chains, 1), ...
                   repmat(size(draws, 1), n_chains, 1), record.AcceptanceRatio(:), ...
                   'VariableNames', {'chain', 'draws', 'draws_kept', 'acceptance_rate'});
    writetable(chains, fullfile('results', 'mh_chains.csv'));
end

function [r_hat, effective_draws] = convergence(x)
    % The potential scale reduction factor and the effective number of draws of Gelman et al.
    % (2013, Bayesian Data Analysis, section 11.4 and 11.5), with each chain split in halves.
    n = floor(size(x, 1)/2);
    x = [x(1:n, :), x(end-n+1:end, :)];
    m = size(x, 2);
    within = mean(var(x));
    pooled_variance = (n - 1)/n*within + var(mean(x));
    r_hat = sqrt(pooled_variance/within);

    % Autocovariances of each half, from the Fourier transform.
    spectrum = abs(fft(x - mean(x), 2*n)).^2;
    autocovariance = real(ifft(spectrum))/n;
    autocorrelation = 1 - (within - mean(autocovariance(1:n, :), 2)*n/(n - 1))/pooled_variance;
    % Add up pairs of autocorrelations until the first pair that is negative.
    pairs = autocorrelation(1:2:n-1) + autocorrelation(2:2:n);
    last = find(pairs < 0, 1) - 1;
    effective_draws = m*n/(2*sum(pairs(1:last)) - 1);
end

function write_irfs(M_, options_, oo_)
    at_mode = table();
    posterior = table();
    period = (0:options_.irf-1)';           % period 0 is the quarter of the shock
    for shock = string(M_.exo_names)'
        for variable = ["Y", "L", "pi", "R"]
            name = variable + "_" + shock;
            labels = table(repmat(shock, options_.irf, 1), repmat(variable, options_.irf, 1), ...
                           period, 'VariableNames', {'shock', 'variable', 'period'});
            irf = oo_.PosteriorIRF.dsge;
            deciles = irf.deciles.(name);
            if height(deciles) == 9
                deciles = deciles';
            end
            at_mode = [at_mode; labels, table(oo_.irfs.(name)', 'VariableNames', {'response'})]; %#ok<AGROW>
            posterior = [posterior; labels, table(irf.Mean.(name)(:), deciles(:, 1), deciles(:, 9), ...
                                     'VariableNames', {'mean', 'p10', 'p90'})]; %#ok<AGROW>
        end
    end
    writetable(at_mode, fullfile('results', 'mode_irfs.csv'));
    writetable(posterior, fullfile('results', 'posterior_irfs.csv'));
end

function write_variance_decomposition(M_, options_, oo_)
    % One row per variable and forecast horizon in quarters, one column per shock.
    horizons = options_.conditional_variance_decomposition(:);
    shares = table();
    for variable = ["Y", "pi", "R"]
        k = strcmp(M_.endo_names, variable);
        values = 100*squeeze(oo_.conditional_variance_decomposition(k, :, :));
        shares = [shares; table(repmat(variable, numel(horizons), 1), horizons, ...
                                'VariableNames', {'variable', 'horizon'}), ...
                  array2table(values, 'VariableNames', M_.exo_names')]; %#ok<AGROW>
    end
    writetable(shares, fullfile('results', 'variance_decomposition.csv'));
end

function write_gdp_growth_decomposition(M_, oo_)
    % One row per quarter. The contributions of the shocks and of the state of the economy
    % before the sample add up to the deviation of quarterly growth from trend.
    k = strcmp(M_.endo_names, 'dlGDP');
    contributions = squeeze(oo_.shock_decomposition(k, :, :))';
    n_quarters = height(contributions);
    dates = table(1966 + floor((0:n_quarters-1)'/4), 1 + mod((0:n_quarters-1)', 4), ...
                  'VariableNames', {'year', 'quarter'});
    names = [M_.exo_names', {'initial_conditions'}];
    writetable([dates, array2table(contributions(:, 1:numel(names)), 'VariableNames', names)], ...
               fullfile('results', 'gdp_growth_decomposition.csv'));
end
