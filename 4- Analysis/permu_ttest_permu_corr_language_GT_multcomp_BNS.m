function [G, C] = permu_ttest_permu_corr_language_GT_multcomp_BNS(S, tag, labelset)
%PERMU_TTEST_PERMU_CORR_LANGUAGE_GT_MULTCOMP_BNS Language-network features of the states: group tests and correlations.
%   [G, C] = permu_ttest_permu_corr_language_GT_multcomp_BNS(S, tag, labelset)
%   Called by run_statistics.m. Parameters: strength, share of strength and
%   laterality of the language networks (mean, SD, coefficient of variation
%   over the windows of each state; extract_language_GT_metrics), for the
%   enlarged and the restricted lists (both analysed).
%   Covariates: S.covariates and S.covariate_sets.

out_dir = fullfile(bns_run_dir(S), 'Analysis', 'Statistical analysis', tag);
F = load_bns_features(S, 'language_GT_metrics', 'language_GT', labelset, tag, {});
[G, C] = permu_ttest_permu_corr_BNS(S, F, ['language_' labelset], out_dir);
end
