%% Example application: ComBat and M-ComBat on simulated data
% Run the script section by section. No external data are needed.

clear; clc; close all;
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'combat_model')));

%% 1. Simulate cortical thickness acquired on three scanners
% 50 regions, 150 subjects. Scanners differ in mean and variance; age has a true effect.
rng(42);
n_regions = 50;
batch = [ones(60, 1); 2 * ones(50, 1); 3 * ones(40, 1)];
n_subjects = numel(batch);
age = 20 + 50 * rand(n_subjects, 1);
sex = double(rand(n_subjects, 1) > 0.5);            % already a dummy variable (0/1)

scanner_shift = [0, 0.25, -0.20];
scanner_scale = [1, 1.4, 0.8];
dat = zeros(n_regions, n_subjects);                 % features x subjects
for s = 1:n_subjects
    b = batch(s);
    dat(:, s) = 2.6 - 0.005 * age(s) + scanner_shift(b) + 0.03 * randn(1) ...
                + 0.12 * scanner_scale(b) * randn(n_regions, 1);
end
mod = [age, sex];                                   % subjects x covariates to preserve

%% 2. Split into training and test
is_test = false(n_subjects, 1);
is_test(1:4:end) = true;                            % subjects from all scanners
is_train = ~is_test;

%% 3. ComBat: estimate on training, apply to test
% The test set is never used to estimate the parameters (no data leakage).
[train_harm, ~, gamma_star, delta_star, stand_mean, mod_mean, var_pooled, batch_levels] = ...
    neurocombat_estimate_inesw_with_ref(dat(:, is_train), batch(is_train), mod(is_train, :), 1, []);

test_harm = neurocombat_apply_inesw_with_ref(dat(:, is_test), batch(is_test), gamma_star, ...
    delta_star, stand_mean, mod_mean, var_pooled, batch_levels);

%% 4. M-ComBat: scanner 1 is the reference
[train_mharm, ~, gamma_star, delta_star, stand_mean, mod_mean, var_pooled, batch_levels, ...
    ~, mod_mean_ref, ref_batch] = ...
    neurocombat_estimate_inesw_with_ref(dat(:, is_train), batch(is_train), mod(is_train, :), 1, 1);

test_mharm = neurocombat_apply_inesw_with_ref(dat(:, is_test), batch(is_test), gamma_star, ...
    delta_star, stand_mean, mod_mean, var_pooled, batch_levels, mod_mean_ref, ref_batch);

% The reference scanner does not change
X_train = dat(:, is_train);
reference = batch(is_train) == 1;
fprintf('Maximum change in the reference scanner: %g\n', ...
        max(max(abs(train_mharm(:, reference) - X_train(:, reference)))));

%% 5. Compare scanners before and after harmonization
sets = {dat(:, is_train), train_harm, train_mharm; dat(:, is_test), test_harm, test_mharm};
labels = {batch(is_train), batch(is_test)};
titles = {'Raw', 'ComBat', 'M-ComBat (reference: scanner 1)'};
rows = {'Training', 'Test'};
colors = lines(3);
figure('Color', 'w', 'Position', [100 100 1100 600]);
for r = 1:2
    for c = 1:3
        subplot(2, 3, (r - 1) * 3 + c);
        hold on;
        subject_mean = mean(sets{r, c}, 1);         % mean thickness of each subject
        for b = 1:3
            y = subject_mean(labels{r} == b);
            plot(b + 0.25 * (rand(size(y)) - 0.5), y, 'o', 'Color', colors(b, :));
            plot(b + [-0.3 0.3], [mean(y) mean(y)], 'k-', 'LineWidth', 2);
        end
        xlim([0.5 3.5]);
        ylim([1.9 3]);
        set(gca, 'XTick', 1:3);
        xlabel('Scanner');
        ylabel('Mean thickness (mm)');
        title([rows{r} ': ' titles{c}]);
    end
end
