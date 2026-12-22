function [bayesdata, bayesdata_without_covariates] = neurocombat_apply_inesw_with_ref(dat, batch, gamma_star, delta_star, stand_mean, mod_mean, var_pooled, batch_levels, mod_mean_ref, ref_batch)
% NEUROCOMBAT_APPLY_INESW_WITH_REF  Harmonize new subjects with estimated ComBat parameters.
%
%   [bayesdata, bayesdata_without_covariates] = neurocombat_apply_inesw_with_ref(dat, ...
%       batch, gamma_star, delta_star, stand_mean, mod_mean, var_pooled, batch_levels, ...
%       mod_mean_ref, ref_batch)
%
%   INPUT
%   dat     [G x M]  Data of the new subjects. Same features, in the same order, as in the
%                    estimation.
%   batch   [M x 1]  Batch labels. Each batch must have been included in the estimation.
%   The other inputs are the outputs of neurocombat_estimate_inesw_with_ref with the same
%   name (ref_batch = ref_batch_used). Omit the last two if no reference batch was used.
%
%   OUTPUT
%   bayesdata                    [G x M]  Harmonized data, in the original units.
%   bayesdata_without_covariates [G x M]  Harmonized data on the standardized scale.
%
%   Nothing is estimated here, and the covariates of the new subjects are not used: data are
%   standardized with the average covariate contribution of the estimation sample (ComBat)
%   or of the reference batch (M-ComBat). For this reason, do not use this function on the
%   subjects of the estimation sample: their harmonized data are returned by
%   neurocombat_estimate_inesw_with_ref.
%   With M-ComBat, new subjects of the reference batch are returned unchanged.
%
%   MATLAB translation by Emma Tassi of the new-data case of neuroCombat_transform, from the
%   Python code of I. Won Sampaio (github.com/inesws/neurocombat_pyClasse), based on
%   neuroCombat by N. Cullen and J.-P. Fortin (github.com/Jfortin1/neuroCombat).

    % Defaults
    if nargin < 9,  mod_mean_ref = []; end
    if nargin < 10, ref_batch    = []; end
    use_ref = ~isempty(ref_batch) && ~isempty(mod_mean_ref);
    batch   = batch(:);
    n_array = size(dat, 2);

    % Dimension checks
    if size(dat, 1) ~= size(gamma_star, 2)
        error('dat has %d features, training had %d.', size(dat,1), size(gamma_star,2));
    end
    if numel(batch) ~= n_array
        error('batch has %d elements, dat has %d subjects.', numel(batch), n_array);
    end

    % Batch check
    [found, loc] = ismember(batch, batch_levels);
    if ~all(found)
        error(['No estimated parameters for batch %s. ' ...
               'Use M-ComBat (estimate function) for a new site.'], mat2str(unique(batch(~found))'));
    end

    % Mean used for standardization: grand mean + average covariate contribution
    if use_ref
        fprintf('[combat-apply] M-ComBat: reference batch %s\n', num2str(ref_batch));
        sm = stand_mean(:, 1) + mean(mod_mean_ref, 2);
    else
        fprintf('[combat-apply] ComBat without reference\n');
        sm = stand_mean(:, 1) + mean(mod_mean, 2);
    end
    SM = sm * ones(1, n_array);
    VP = sqrt(var_pooled) * ones(1, n_array);

    % Standardization
    s_data = (dat - SM) ./ VP;

    % Batch effect removal
    G_ = gamma_star(loc, :)';
    D_ = delta_star(loc, :)';
    bayesdata_without_covariates = (s_data - G_) ./ sqrt(D_);

    % Back to the original units
    bayesdata = bayesdata_without_covariates .* VP + SM;

    % New subjects of the reference batch keep their original values
    if use_ref
        is_ref = (batch == ref_batch);
        if any(is_ref)
            bayesdata(:, is_ref) = dat(:, is_ref);
            bayesdata_without_covariates(:, is_ref) = s_data(:, is_ref);
        end
    end
end
