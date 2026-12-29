% Solve the RBC model with log utility in consumption and leisure with Dynare and write its
% business cycle moments to results/moments.csv. Run this script from its own folder, with
% Dynare on the MATLAB path.
%
% The moments are the theoretical moments of the variables in logs after HP filtering
% (lambda = 1600), so nothing is simulated.

dynare rbc_log_leisure   % clears the workspace

if ~isfolder('results')
    mkdir('results');
end

variable = {'Y'; 'C'; 'I'; 'N'; 'PROD'; 'W'; 'RF'; 'A'};
[~, position] = ismember(variable, oo_.var_list);
output = position(1);

% oo_.autocorr{j}(a, b) is the correlation of variable a at t with variable b at t-j.
sd = sqrt(diag(oo_.var));
correlation = oo_.var ./ (sd * sd');

moments = table(variable);
moments.sd = sd(position);
moments.relative_sd = sd(position) / sd(output);
moments.corr_output = correlation(position, output);
moments.autocorrelation = diag(oo_.autocorr{1}(position, position));
moments.corr_output_lag4 = oo_.autocorr{4}(position, output);      % with output at t-4
moments.corr_output_lead4 = oo_.autocorr{4}(output, position)';    % with output at t+4
writetable(moments, fullfile('results', 'moments.csv'));
