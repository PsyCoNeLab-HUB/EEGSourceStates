function [G, C] = permu_ttest_permu_corr_language_GT_multcomp_BNS(S, tag, labelset)
%PERMU_TTEST_PERMU_CORR_LANGUAGE_GT_MULTCOMP_BNS Language-network features of the states: group tests and correlations.
%   [G, C] = permu_ttest_permu_corr_language_GT_multcomp_BNS(S, tag, labelset)
%   Called by run_statistics.m. Parameters: strength, share of strength and
%   laterality of the language networks (mean, SD, coefficient of variation
%   over the windows of each state; extract_language_GT_metrics), for the
%   enlarged and the restricted lists (both analysed).
%   Not tested (kept in the stage 3 results): the coefficient of variation
%   of the laterality (LICoeffVar*). The laterality is signed, its mean
%   over a state's windows can be near 0 or change sign between
%   recordings, and SD / mean then has no stable meaning.
%   Covariates: S.covariates and S.covariate_sets.

out_dir = fullfile(analysis_dir(S), 'Statistical analysis', tag);
F = load_bns_features(S, 'language_GT_metrics', 'language_GT', labelset, tag, {});
F = F(~startsWith(F.feature, 'LICoeffVar'), :);
[G, C] = permu_ttest_permu_corr_BNS(S, F, ['language_' labelset], out_dir);
end
