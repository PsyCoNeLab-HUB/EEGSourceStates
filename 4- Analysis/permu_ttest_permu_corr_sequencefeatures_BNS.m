function [G, C] = permu_ttest_permu_corr_sequencefeatures_BNS(S, tag, labelset)
%PERMU_TTEST_PERMU_CORR_SEQUENCEFEATURES_BNS Markov and information features of the state sequences: group tests and correlations.
%   [G, C] = permu_ttest_permu_corr_sequencefeatures_BNS(S, tag, labelset)
%   tag       '<inv>_<band>_<conn>' of stage 3, e.g. 'eloreta_alpha_wpli'
%   labelset  'raw' or 'smoothed'
%   The family 'sequence_<labelset>' (S.sequence_features): the features
%   stage 3 computed from each recording's state sequence
%   (extract_sequence_features, sequence_measures): Memory,
%   Irreversibility, ReturnEnrichment, SwitchEntropy, CoverageEntropy,
%   SyntaxZ (one value per recording, state 0) and DwellCoVRatio (one per
%   state). NonStationarity is not tested (stage 3 computes it for raw
%   labels, descriptive): its null, first-order Markov surrogates, does not
%   centre it for state runs whose durations are not geometric (the
%   overlap of the windows makes one-window runs rare), so its excess
%   follows the regularity of the dwell times, which DwellCoVRatio already
%   measures; for smoothed labels it is not computed at all. A feature that
%   could not be computed for anyone (SyntaxZ with too few switches) is
%   left out; one missing for some recordings is a missing value. Every group
%   comparison and correlation set, as the other families
%   (permu_ttest_permu_corr_BNS). Writes sequence_<labelset>_group_comparison.csv
%   and sequence_<labelset>_correlations.csv (Analysis/Statistical analysis/<tag>).
params = {'Memory', 'Irreversibility', 'ReturnEnrichment', 'SwitchEntropy', ...
          'CoverageEntropy', 'SyntaxZ', 'DwellCoVRatio'};
out_dir = fullfile(analysis_dir(S), 'Statistical analysis', tag);
folder = fullfile(bns_run_dir(S), 'Results');
if strcmp(labelset, 'smoothed'), folder = fullfile(bns_run_dir(S), 'Results - smoothing'); end
if isempty(dir(fullfile(folder, ['sequence_features_*_' tag '.mat'])))
    error('permu_sequencefeatures:missing', ['No sequence features of stage 3 for %s (%s labels): run stage 3 ' ...
        'again (the clustering is reused)'], tag, labelset);
end
F = load_bns_features(S, 'sequence_features', 'sequencefeatures', labelset, tag, params);
[G, C] = permu_ttest_permu_corr_BNS(S, F, ['sequence_' labelset], out_dir);
end
