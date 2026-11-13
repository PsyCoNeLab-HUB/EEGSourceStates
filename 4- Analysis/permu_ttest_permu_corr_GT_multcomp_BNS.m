function [G, C] = permu_ttest_permu_corr_GT_multcomp_BNS(S, tag, labelset)
%PERMU_TTEST_PERMU_CORR_GT_MULTCOMP_BNS Graph metrics of the states: group tests and correlations.
%   [G, C] = permu_ttest_permu_corr_GT_multcomp_BNS(S, tag, labelset)
%   Called by run_statistics.m. Parameters: mean, SD and coefficient of
%   variation of the node strength, clustering coefficient and
%   characteristic path length of the windows of each state
%   (extract_GT_metrics; small-worldness is not computed, see
%   gt_window_metrics). Covariates: S.covariates and S.covariate_sets.
%   tag and labelset as permu_ttest_permu_corr_microfeatures_multcomp_BNS.

%% 1.1. Define basic param
params = {'MeanStrength', 'StrengthStdDev', 'StrengthCoeffVar', 'MeanClustCoeff', 'ClustCoeffStdDev', ...
          'ClustCoeffCoeffVar', 'MeanCPL', 'CPLStdDev', 'CPLCoeffVar'};
out_dir = fullfile(bns_run_dir(S), 'Analysis', 'Statistical analysis', tag);

%% 2. Load the features of every group
F = load_bns_features(S, 'GT_metrics', 'GT', labelset, tag, params);

%% 3. Group comparisons and correlations
[G, C] = permu_ttest_permu_corr_BNS(S, F, ['GT_' labelset], out_dir);
end
