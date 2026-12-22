function [bayesdata, bayesdata_without_covariates, gamma_star, delta_star, stand_mean, mod_mean, var_pooled, batch_levels, B_hat, mod_mean_ref, ref_batch_used] = ...
    neurocombat_estimate_inesw_with_ref(dat, batch, mod, parametric, ref_batch)
% NEUROCOMBAT_ESTIMATE_INESW_WITH_REF  Estimate ComBat parameters and harmonize the data.
%
%   [bayesdata, bayesdata_without_covariates, gamma_star, delta_star, stand_mean, ...
%    mod_mean, var_pooled, batch_levels, B_hat, mod_mean_ref, ref_batch_used] = ...
%       neurocombat_estimate_inesw_with_ref(dat, batch, mod, parametric, ref_batch)
%
%   ref_batch = []     ComBat: all batches are moved to a common scale (mean of the batches
%                      weighted by their number of subjects).
%   ref_batch = label  M-ComBat: the reference batch is returned unchanged and the other
%                      batches are moved to its scale.
%
%   G = features, N = subjects, K = batches (sites or scanners), P = covariates
%
%   INPUT
%   dat         [G x N]  Data. No missing values, no feature constant across subjects.
%   batch       [N x 1]  Numeric label of the batch of each subject.
%   mod         [N x P]  Biological covariates to preserve, [] if none. No intercept.
%                        Categorical covariates as dummy variables, without one category.
%   parametric           1 = parametric empirical Bayes (default), 0 = non-parametric.
%   ref_batch            Label of the reference batch, [] for none (default).
%
%   OUTPUT
%   bayesdata                    [G x N]  Harmonized data, in the original units.
%   bayesdata_without_covariates [G x N]  Harmonized data on the standardized scale, before
%                                         mean, variance and covariate effects are added back.
%   gamma_star      [K x G]  Additive batch effects (0 for the reference).
%   delta_star      [K x G]  Multiplicative batch effects, as variances (1 for the reference).
%   stand_mean      [G x N]  Grand mean of each feature, repeated for each subject.
%   mod_mean        [G x N]  Contribution of the covariates for each subject.
%   var_pooled      [G x 1]  Residual variance (reference subjects only, if there is one).
%   batch_levels    [K x 1]  Batch labels, in the row order of gamma_star and delta_star.
%   B_hat       [(K+P) x G]  Regression coefficients: batches first, then covariates.
%   mod_mean_ref    [G x Nr] mod_mean of the reference subjects, [] if no reference.
%   ref_batch_used           Label of the reference batch used, [] if none.
%
%   Use neurocombat_apply_inesw_with_ref to harmonize new subjects with these parameters.
%
%   MATLAB translation by Emma Tassi of neuroCombat_estimate, from the Python code of
%   I. Won Sampaio (github.com/inesws/neurocombat_pyClasse), based on neuroCombat by
%   N. Cullen and J.-P. Fortin (github.com/Jfortin1/neuroCombat).
%   Requires the functions in helper_functions.

    % Defaults
    if nargin < 4 || isempty(parametric), parametric = 1; end
    if nargin < 5, ref_batch = []; end
    batch = batch(:);

    % Constant rows
    sds = std(dat, 0, 2);
    if any(sds == 0)
        error('Error. There are rows with constant values across samples. Remove these rows and rerun ComBat.')
    end

    % Batches
    batchmod = dummyvar(categorical(batch));
    n_batch  = size(batchmod, 2);
    batch_levels = unique(batch);
    fprintf('[combat] Found %d batches\n', n_batch);
    batches = cell(1, n_batch);
    for i = 1:n_batch
        batches{i} = find(batch == batch_levels(i));
    end
    n_batches = cellfun(@length, batches);
    n_array   = sum(n_batches);

    % Reference batch (M-ComBat): its column of the design becomes the intercept, so the
    % other batch coefficients are differences from the reference
    ref_level = [];
    if ~isempty(ref_batch)
        ref_level = find(batch_levels == ref_batch);
        if isempty(ref_level)
            warning('[combat] ref_batch not found: no reference is used.');
        else
            fprintf('[combat] Using batch %s as reference batch\n', num2str(ref_batch));
            batchmod(:, ref_level) = 1;
        end
    end

    % Design matrix: K batch columns, then P covariates (intercept columns are removed)
    if ~isempty(mod)
        mod(:, all(mod == 1, 1)) = [];
    end
    design = [batchmod mod];
    fprintf('[combat] Adjusting for %d covariate(s) of covariate level(s)\n', size(design,2) - n_batch)

    % Confounding check
    if rank(design) < size(design,2)
        nn = size(design,2);
        if nn == (n_batch+1)
            error('Error. The covariate is confounded with batch. Remove the covariate and rerun ComBat.')
        end
        if nn > (n_batch+1)
            temp = design(:, (n_batch+1):nn);
            if rank(temp) < size(temp,2)
                error('Error. The covariates are confounded. Please remove one or more of the covariates so the design is not confounded.')
            else
                error('Error. At least one covariate is confounded with batch. Please remove confounded covariates and rerun ComBat.')
            end
        end
    end

    % Standardization: least squares fit, then removal of grand mean and covariate effects
    fprintf('[combat] Standardizing Data across features\n')
    B_hat = (design' * design) \ (design' * dat');
    if isempty(ref_level)
        % ComBat: weighted mean of the batches, residual variance on all subjects
        grand_mean = (n_batches / n_array) * B_hat(1:n_batch, :);
        var_pooled = ((dat - (design*B_hat)').^2) * repmat(1/n_array, n_array, 1);
    else
        % M-ComBat: mean and residual variance of the reference batch
        grand_mean = B_hat(ref_level, :);
        idx_ref    = batches{ref_level};
        n_ref      = n_batches(ref_level);
        var_pooled = ((dat(:, idx_ref) - (design(idx_ref,:)*B_hat)').^2) * repmat(1/n_ref, n_ref, 1);
    end
    stand_mean = grand_mean' * ones(1, n_array);
    % Null variances are replaced by the median of the others
    wh = (var_pooled == 0);
    if any(wh)
        var_pooled(wh) = median(var_pooled(~wh));
    end
    tmp = design;
    tmp(:, 1:n_batch) = 0;
    mod_mean = (tmp * B_hat)';
    s_data = (dat - stand_mean - mod_mean) ./ (sqrt(var_pooled) * ones(1, n_array));

    % Location and scale of each batch, and hyperparameters of their priors
    fprintf('[combat] Fitting L/S model and finding priors\n')
    batch_design = design(:, 1:n_batch);
    gamma_hat = (batch_design' * batch_design) \ (batch_design' * s_data');
    delta_hat = zeros(n_batch, size(dat,1));
    for i = 1:n_batch
        delta_hat(i,:) = var(s_data(:, batches{i}), 0, 2)';
    end
    delta_hat(delta_hat == 0) = 1;
    gamma_bar = mean(gamma_hat, 2)';
    t2        = var(gamma_hat, 0, 2)';
    a_prior = zeros(1, n_batch);
    b_prior = zeros(1, n_batch);
    for i = 1:n_batch
        a_prior(i) = aprior(delta_hat(i,:));
        b_prior(i) = bprior(delta_hat(i,:));
    end

    % Empirical Bayes estimates
    gamma_star = zeros(n_batch, size(dat,1));
    delta_star = zeros(n_batch, size(dat,1));
    if parametric
        fprintf('[combat] Finding parametric adjustments\n')
        for i = 1:n_batch
            temp = itSol(s_data(:, batches{i}), gamma_hat(i,:), delta_hat(i,:), gamma_bar(i), t2(i), a_prior(i), b_prior(i), 0.0001);
            gamma_star(i,:) = temp(1,:);
            delta_star(i,:) = temp(2,:);
        end
    else
        fprintf('[combat] Finding non-parametric adjustments\n')
        for i = 1:n_batch
            temp = inteprior(s_data(:, batches{i}), gamma_hat(i,:), delta_hat(i,:));
            gamma_star(i,:) = temp(1,:);
            delta_star(i,:) = temp(2,:);
        end
    end
    % No correction for the reference batch
    if ~isempty(ref_level)
        gamma_star(ref_level, :) = 0;
        delta_star(ref_level, :) = 1;
    end

    % Adjustment: remove batch effects, then go back to the original units
    fprintf('[combat] Adjusting the Data\n')
    bayesdata = s_data;
    for i = 1:n_batch
        idx = batches{i};
        bayesdata(:, idx) = (bayesdata(:, idx) - (batch_design(idx,:) * gamma_star)') ./ ...
                            (sqrt(delta_star(i,:))' * ones(1, n_batches(i)));
    end
    bayesdata_without_covariates = bayesdata;
    bayesdata = bayesdata .* (sqrt(var_pooled) * ones(1, n_array)) + stand_mean + mod_mean;
    % Reference subjects keep their original values
    if ~isempty(ref_level)
        bayesdata(:, batches{ref_level}) = dat(:, batches{ref_level});
    end

    % Extra outputs for the apply function
    if ~isempty(ref_level)
        mod_mean_ref   = mod_mean(:, batches{ref_level});
        ref_batch_used = ref_batch;
    else
        mod_mean_ref   = [];
        ref_batch_used = [];
    end
end
