function D = duration_checks(S, tag, label_set, out_dir)
%DURATION_CHECKS Rank-based, outlier and coverage checks of the group differences in state duration.
%   D = duration_checks(S, tag, label_set) reads the mean duration and the
%   coverage of every state that stage 4 tests (microfeatures of stage 3,
%   load_bns_features; label_set 'raw' or 'smoothed') and, for each
%   comparison of S.comparisons and each state, checks the duration
%   difference with duration_rank_summary: medians and IQR per group,
%   Hodges-Lehmann shift and Cliff's delta, a rank test (van Elteren within
%   the strata of the subject-table column S.duration_strata, e.g. the site
%   or dataset; Wilcoxon rank sum when it is ''), Hedges' g with and without
%   the outliers of each stratum (more than 3 IQR beyond its quartiles),
%   how much of the duration the coverage already gives (R^2) and the
%   difference beyond coverage (ANCOVA on coverage and coverage^2, as stage
%   3 tests: adjusted difference, d and permutation p).
%   Effects are A - B of each comparison, as in the stage 4 tables;
%   S.n_perm permutations, S.seed. A group x change comparison (pair_by
%   and change) is checked on the subjects' changes in duration and in
%   coverage (C1 - C0; the outlier rows give the subject and its change);
%   a paired comparison is left out (a note says so): its stage 4 test
%   is within subject.
%   Writes Statistical analysis/<tag>/durations_<label_set>.csv (one row
%   per comparison and state) and durations_<label_set>_outliers.csv (the
%   recordings flagged, their group A or B of the comparison, and their
%   stratum's median), or into out_dir when
%   given. These are robustness checks to read next to the duration tests
%   of the family microfeatures_<label_set>; they are not a test family
%   and do not enter the FDR over families.
%   Why: a group difference in mean duration can come from a few
%   recordings with extreme values (e.g. a very slow alpha rhythm), and the
%   durations can largely restate the coverage; a rank test, the outliers
%   and the coverage show both.
if nargin < 4 || isempty(out_dir), out_dir = fullfile(analysis_dir(S), 'Statistical analysis', tag); end
strata_column = '';
if isfield(S, 'duration_strata'), strata_column = char(S.duration_strata); end
F = load_bns_features(S, 'microfeatures', 'microfeatures', label_set, tag, {'MeanDuration', 'Coverage'});
ids = unique(F.id, 'stable');
K = max(F.state);
dur = nan(numel(ids), K);  cov = nan(numel(ids), K);
[~, r] = ismember(F.id, ids);
m = F.feature == "MeanDuration";
dur(sub2ind(size(dur), r(m), F.state(m))) = F.value(m);
m = F.feature == "Coverage";
cov(sub2ind(size(cov), r(m), F.state(m))) = F.value(m);
T = read_subject_table(S);
[found, row] = ismember(ids, string(T.(S.id_column)));
if ~all(found)
    error('duration_checks:join', 'Subjects with EEG features but no row in the subject table: %s', strjoin(ids(~found), ', '));
end
T = T(row, :);
strata = strings(numel(ids), 1);
if ~isempty(strata_column)
    if ~ismember(strata_column, T.Properties.VariableNames)
        error('duration_checks:strata', 'S.duration_strata: column %s is not in the subject table', strata_column);
    end
    strata = string(T.(strata_column));
end
opts = struct('n_perm', 10000, 'seed', 1, 'outlier_iqr', 3);
if isfield(S, 'n_perm'), opts.n_perm = S.n_perm; end
if isfield(S, 'seed'), opts.seed = S.seed; end
if isfield(S, 'group_test'), opts.null = S.group_test; end
D = table();  O = table();
for c = 1:numel(S.comparisons)
    cmp = S.comparisons(c);
    dk = dur;  ck = cov;  st = strata;  idk = ids;
    if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by)
        [~, U] = evalc('comparison_units(T, cmp, '''', S.id_column)');
        if strcmp(U.kind, 'paired')
            fprintf('Duration checks: %s is a paired comparison, left out (the checks compare groups)\n', cmp.name);
            continue
        end
        % change: each subject's change in duration and in coverage, compared between the groups
        dk = dur(U.row1, :) - dur(U.row0, :);  ck = cov(U.row1, :) - cov(U.row0, :);
        st = strata(U.row1);  idk = U.subject;  inA = U.isA;  inB = ~U.isA;
    else
        inA = select_subjects(T, cmp.A);
        inB = select_subjects(T, cmp.B);
        if any(inA & inB), error('duration_checks:comparison', '%s: subjects in both groups', cmp.name); end
    end
    if nnz(inA) < 2 || nnz(inB) < 2, continue; end
    sel = find(inA | inB);
    for k = 1:K
        [R, o] = duration_rank_summary(dk(sel, k), ck(sel, k), inA(sel), st(sel), opts);
        D = [D; [table(string(cmp.name), string(label_set), k, 'VariableNames', {'Comparison', 'labels', 'state'}), R]]; %#ok<AGROW>
        for i = sel(o)'
            j = sel(st(sel) == st(i) & ~isnan(dk(sel, k)));
            grp = "A";
            if ~inA(i), grp = "B"; end
            O = [O; table(string(cmp.name), string(label_set), k, idk(i), grp, st(i), dk(i, k), ...
                median(dk(j, k)), ck(i, k), 'VariableNames', {'Comparison', 'labels', 'state', 'id', 'group', ...
                'stratum', 'duration', 'stratum_median', 'coverage'})]; %#ok<AGROW>
        end
    end
end
if ~isfolder(out_dir), mkdir(out_dir); end
writetable(D, fullfile(out_dir, ['durations_' label_set '.csv']));
writetable(O, fullfile(out_dir, ['durations_' label_set '_outliers.csv']));
strat = 'no strata';
if ~isempty(strata_column), strat = ['strata: ' strata_column]; end
fprintf('Duration checks, %s labels (%s): %d comparison x state rows, %d with rank p < 0.05, %d outliers\n', ...
    label_set, strat, height(D), nnz(D.rank_p < 0.05), height(O));
for i = find(D.rank_p < 0.05 | abs(D.g) >= 0.3)'
    fprintf('  %s, state %d: g %+.2f (%+.2f without %d outliers), %s p %.4f, R^2 on coverage %.2f, d beyond coverage %+.2f (p %.3f)\n', ...
        D.Comparison(i), D.state(i), D.g(i), D.g_without_outliers(i), D.n_outliers(i), D.rank_test(i), D.rank_p(i), ...
        D.r2_on_coverage(i), D.d_beyond_coverage(i), D.p_beyond_coverage(i));
end
end
