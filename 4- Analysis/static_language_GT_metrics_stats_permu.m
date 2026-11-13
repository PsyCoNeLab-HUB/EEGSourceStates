function [G, C] = static_language_GT_metrics_stats_permu(S, inv, band, which_static)
%STATIC_LANGUAGE_GT_METRICS_STATS_PERMU Language networks in the static connectivity: group tests and correlations.
%   [G, C] = static_language_GT_metrics_stats_permu(S, inv, band, which_static)
%   Called by run_statistics.m. Strength, share of strength and laterality
%   of each language list (enlarged and restricted), with the definitions
%   of stage 3 (extract_language_GT_metrics: regions matched by name;
%   laterality on mean edge weight). which_static as
%   load_static_matrices. Needs S.language_file for the atlas (S.dynamic only).

%% 1. Static matrices of every subject
[W, ids, roi_labels] = load_static_matrices(S, inv, band, which_static);

%% 2. Language-network values of each subject's matrix
opt = struct('cCAT', 1, 'language_file', S.language_file);
rows = cell(numel(ids), 1);
for s = 1:numel(ids)
    R = extract_language_GT_metrics(opt, {1}, W(:, :, s), {W(:, :, s)}, 1, roi_labels);
    names = fieldnames(R);
    names = names(startsWith(names, 'Mean'));
    v = cellfun(@(n) double(R.(n){1}), names);
    rows{s} = table(repmat(ids(s), numel(names), 1), string(erase(names, 'Mean')), zeros(numel(names), 1), v, ...
        'VariableNames', {'id', 'feature', 'state', 'value'});
end
F = vertcat(rows{:});

%% 3. Group comparisons and correlations
tag = sprintf('%s_%s_%s', inv, band, S.conn{S.co});
out_dir = fullfile(bns_run_dir(S), 'Analysis', 'Statistical analysis', tag);
[G, C] = permu_ttest_permu_corr_BNS(S, F, ['static_language_' which_static], out_dir);
end
