function report = check_sample_sizes(S, ids)
%CHECK_SAMPLE_SIZES Recordings of every comparison and correlation set against what their tests need.
%   report = check_sample_sizes(S), called by run_statistics before the
%   families (after the spectral profile, whose measures can be
%   covariates): the recordings of every comparison and correlation set,
%   against what their tests need. A comparison needs at least 2
%   recordings per group and the covariates + 4 in all (perm_ancova_maxT:
%   2 residual degrees of freedom); a correlation the covariates + 4
%   recordings with the score (perm_partial_corr_maxT). Those that cannot
%   be tested give rows of NaN (comparisons) or no rows (correlations) in
%   every family: a warning names them here, once, with their numbers.
%   The covariates are counted as the tests use them: per comparison or
%   correlation set, those usable_covariates keeps (a covariate missing in
%   a group, constant, collinear or of one value in one group is left out
%   there, and named), a text covariate one column per level but the first,
%   a numeric one in S.categorical_covariates one per value but the first.
%   Recordings: those of stage 1 with outputs (stage1_summary.csv, status
%   ok, or skipped (up to date) when run_all reused them) with a row
%   in the subject table and every covariate used.
%   report = check_sample_sizes(S, ids) counts the recordings of subject
%   IDs ids instead (check_subject_table, before stage 1; the PSD
%   statistics). A covariate the pipeline makes later with these settings
%   (the spectral profile with S.spectral_profile, the IAF of stage 1 with
%   bands anchored on it) and not yet in the table is not counted, with a
%   note; one these settings never make is named in a warning.
%   Also:
%   - a note when one group of a comparison is at least 3 times larger
%     than the other: with unequal groups and variances the groups are not
%     exchangeable under the null; with the z of each permutation on its
%     own degrees of freedom (as PALM) the p-values
%     stayed at or below their level in a simulation of 8 against 30
%     recordings with 3 times the SD (the raw statistics gave up to about
%     twice too many below 0.01; docs/validation.md, "Unequal groups"),
%     but the family-wise error of a family's max-statistic and of the
%     NBS rose above alpha; sign flips (S.group_test 'sign_flip') hold
%     them for symmetric values only ("Sign flips and permutations under
%     the null");
%   - a warning naming the numeric covariates not in
%     S.categorical_covariates with 3 to 5 distinct whole values (a site
%     coded 1, 2, 3 enters as one straight line, not as categories);
%   - with S.correlation_test 'permutation' and Pearson, a warning
%     (run_statistics:leverage) for a score with a recording of high
%     leverage; with 'wild_bootstrap' (the default), a warning
%     (run_statistics:wild_bootstrap_draws) when a correlation set has so
%     few recordings n that its 2^(n - 1) distinct draws are fewer than
%     S.n_perm (p values no finer than about 1 / 2^(n - 1));
%   - a paired comparison (pair_by): its pairs (the subjects with a
%     recording on both sides; those on one side only are named), the
%     covariates its test can use (its own, .covariates) and, when every
%     sign pattern is drawn (2^n - 1 <= S.n_perm), the smallest p possible,
%     2 / 2^n; a warning (run_statistics:paired_draws) with fewer than 6
%     pairs, whose p cannot be below 0.05. A group x change comparison
%     (pair_by and change): the subjects of each group with both
%     recordings, with S.covariates as the group comparisons;
%   - with S.group_test 'sign_flip', a warning
%     (run_statistics:sign_flip_draws) when a comparison has so few
%     recordings that its 2^(n - 1) distinct sign patterns are fewer than
%     S.n_perm;
%   - the IDs of the table matched to recordings ignoring case or leading
%     zeros (read_subject_table);
%   - a warning (run_statistics:bands_skipped) for each band anchored on
%     the IAF that stage 1 left out of some recordings (its edges did not
%     fit their IAF: stage1_summary.csv, bands_skipped), with how many of
%     each group of every comparison: a group losing more recordings than
%     the other is selected by its IAF.
%   report: one row per comparison or correlation set (kind, name, n,
%   needed, testable); empty without recordings or a subject table.
report = table('Size', [0 5], 'VariableTypes', {'string', 'string', 'string', 'double', 'logical'}, ...
    'VariableNames', {'kind', 'name', 'n', 'needed', 'testable'});
if ~isempty(S.subs_info) && ~isfile(S.subs_info), return; end   % without a table: the one built from the recordings
if nargin < 2
    f = fullfile(S.results, 'Connectivity', 'stage1_summary.csv');
    if ~isfile(f), return; end
    o = detectImportOptions(f, 'FileType', 'text', 'Delimiter', ',');   % run_all writes commas
    o = setvartype(o, intersect({'file', 'status', 'bands_skipped'}, o.VariableNames), 'string');
    R = readtable(f, o);
    if ~all(ismember({'file', 'status'}, R.Properties.VariableNames)), return; end
    done = R.status == "ok" | R.status == "skipped (up to date)";      % outputs made now or reused
    [~, stems] = cellfun(@fileparts, cellstr(R.file(done)), 'UniformOutput', false);
    ids = subject_ids(S, stems);
    if ismember('bands_skipped', R.Properties.VariableNames), skipped = R.bands_skipped(done); end
end
try
    [T, matched] = read_subject_table(S);
catch err
    if ~isempty(S.subs_info) || ~strcmp(err.identifier, 'read_subject_table:none'), rethrow(err); end
    return                                       % no table and no recordings yet
end
if height(matched)
    fprintf('Subject IDs matched to the recordings ignoring case, leading zeros or separators at the end: %s\n', ...
        strjoin(matched.table_id + " -> " + matched.recording_id, ', '));
end
T = T(ismember(T.(S.id_column), string(ids)), :);
catg = {};
if isfield(S, 'categorical_covariates'), catg = cellstr(S.categorical_covariates); end
fprintf('Sample sizes (recordings in the subject table, with the covariates each test can use):\n');
categorical_warning(T, S, catg);
covs = available(T, S.covariates, 'S.covariates', S);
Zg = [];  zg_names = {};
if ~isempty(T), [Zg, zg_names] = covariate_matrix(T, covs, catg); end
if exist('skipped', 'var'), skipped_bands(S, T, string(ids), skipped); end
for k = 1:numel(S.comparisons)
    c = S.comparisons(k);
    if isfield(c, 'pair_by') && ~isempty(c.pair_by)   % paired or group x change: pairs of recordings
        report = paired_sizes(report, S, T, c, Zg, zg_names, catg);
        continue
    end
    try
        inA = select_subjects(T, c.A);
        inB = select_subjects(T, c.B);
    catch err
        warning('run_statistics:sample_size', 'Comparison %s: %s', c.name, err.message);
        continue
    end
    sel = inA | inB;
    note = '';  Z = zeros(nnz(sel), 0);  names = {};
    if nnz(inA) >= 2 && nnz(inB) >= 2
        [Z, names, note] = usable_covariates(Zg(sel, :), zg_names, c.name, double(inA(sel)));
    end
    okr = all(~isnan(Z), 2);
    a = inA(sel);  nA = nnz(a & okr);  nB = nnz(~a & okr);
    need = size(Z, 2) + 4;
    ok = nA >= 2 && nB >= 2 && nA + nB >= need;
    fprintf('  comparison %s: %d and %d, %d covariate column(s) (%s)%s\n', c.name, nA, nB, size(Z, 2), ...
        list_or_none(names), verdict(ok));
    if ~isempty(note), fprintf('    %s\n', note); end
    if ok && max(nA, nB) >= 3 * min(nA, nB)
        fprintf(['    groups of %d and %d (one at least 3 times the other): with unequal variances too, the groups ' ...
            'are not exchangeable. In simulations of such groups (the smaller with 3 times the SD), with ' ...
            'permutations each test''s p held its level, but the family-wise error of the max-statistic ' ...
            '(p_maxT, family_p, on which the selection rests) was 0.07 at 0.05 (10 and 25, 5 columns; it may ' ...
            'be higher in larger families) and that of the NBS 0.19 (10 and 30). Sign flips ' ...
            '(S.group_test = ''sign_flip'') hold both near 0.05 for symmetric values, not for skewed ones. ' ...
            'Read the family results with the group SDs (docs/validation.md, "Unequal groups", "Sign flips ' ...
            'and permutations under the null")\n'], nA, nB);
    end
    if ok && strcmp(S.group_test, 'sign_flip') && 2 ^ (nA + nB - 1) < S.n_perm
        warning('run_statistics:sign_flip_draws', ['Comparison %s: %d recordings, so the sign flips have only ' ...
            '2^(n - 1) = %d distinct draws (up to their sign) for %d draws asked: its p values are no finer than ' ...
            'about 1 / %d. S.group_test = ''permutation'' is finer, exact for exchangeable recordings, but rejects ' ...
            'too often when a smaller group is more variable'], c.name, nA + nB, 2 ^ (nA + nB - 1), S.n_perm, ...
            2 ^ (nA + nB - 1));
    end
    report(end + 1, :) = {"comparison", string(c.name), sprintf('%d + %d', nA, nB), need, ok}; %#ok<AGROW>
    if ~ok
        warning('run_statistics:sample_size', ['Comparison %s: %d and %d recordings with %d covariate column(s): ' ...
            'not testable (needs at least 2 per group and %d in all, the covariates + 4); its rows will be NaN'], ...
            c.name, nA, nB, size(Z, 2), need);
    end
end
sets = S.correlations;                       % with the covariate sets, as permu_ttest_permu_corr_BNS
for k = 1:numel(S.covariate_sets)
    cs = S.covariate_sets(k);
    base = S.correlations(strcmp({S.correlations.name}, cs.correlations));
    if isempty(base), continue; end              % warned there
    base.name = cs.name;
    base.covariates = cs.covariates;
    if isfield(cs, 'columns') && ~isempty(cs.columns), base.columns = cs.columns; end
    sets(end + 1) = base; %#ok<AGROW>
end
for k = 1:numel(sets)
    cs = sets(k);
    sc = set_scales(T, cs.columns, cs.covariates, S);   % joined measures only when named exactly, as the tests
    sc = sc(arrayfun(@(v) isnumeric(T.(v)), sc));
    if isempty(sc)
        fprintf('  correlations %s: no numeric column matches %s%s\n', cs.name, cs.columns, verdict(false));
        report(end + 1, :) = {"correlations", string(cs.name), "0", NaN, false}; %#ok<AGROW>
        warning('run_statistics:sample_size', 'Correlation set %s: no numeric column of the subject table matches %s: not tested', ...
            cs.name, cs.columns);
        continue
    end
    try
        insub = select_subjects(T, cs.subjects);
        [Zc, zc_names] = covariate_matrix(T(insub, :), available(T, cs.covariates, cs.name, S), catg);
    catch err
        warning('run_statistics:sample_size', 'Correlation set %s: %s', cs.name, err.message);
        continue
    end
    [Zc, zc_names, note] = usable_covariates(Zc, zc_names, cs.name, []);
    okc = all(~isnan(Zc), 2);
    n = zeros(1, numel(sc));
    lev = strings(0, 1);
    for j = 1:numel(sc)
        x = double(T.(sc(j))(insub));
        if cs.zero_as_missing, x(x == 0) = NaN; end
        n(j) = nnz(~isnan(x) & okc);
        h = score_leverage(x, Zc, okc, S);
        if ~isempty(h), lev(end + 1) = sprintf('%s (h = %.2f > %.2f, n = %d)', sc(j), h(1), h(2), n(j)); end %#ok<AGROW>
    end
    if ~isempty(lev)
        warning('run_statistics:leverage', ['Correlation set %s: score(s) with a recording of high leverage ' ...
            '(largest h over 3 p / n, p the columns of [1, covariates, score]): %s. With such scores and a ' ...
            'spread of the feature that changes with the score, the HC3 permutation test can reject more ' ...
            'often than alpha with fewer than about 100 recordings (docs/validation.md); ' ...
            'S.correlation_test = ''wild_bootstrap'' or S.correlation_type = ''spearman'' are safer'], ...
            cs.name, strjoin(lev, ', '));
    end
    needc = size(Zc, 2) + 4;
    m = min(n(n >= needc));                          % the fewest recordings of a tested score
    if strcmp(S.correlation_test, 'wild_bootstrap') && ~isempty(m) && 2 ^ (m - 1) < S.n_perm
        warning('run_statistics:wild_bootstrap_draws', ['Correlation set %s: %d recordings at the fewest, so the ' ...
            'wild bootstrap has only 2^(n - 1) = %d distinct draws (sign patterns, up to their sign) for %d ' ...
            'draws asked: its p values are no finer than about 1 / %d. S.correlation_test = ''permutation'' ' ...
            '(n! orderings) is finer, exact when feature and score are independent, but rejects too often when ' ...
            'the spread of a feature changes with the score'], cs.name, m, 2 ^ (m - 1), S.n_perm, 2 ^ (m - 1));
    end
    ok = max(n) >= needc;
    fprintf('  correlations %s: %d score(s), %d to %d recordings, %d covariate column(s) (%s)%s\n', cs.name, numel(sc), ...
        min(n), max(n), size(Zc, 2), list_or_none(zc_names), verdict(ok));
    if ~isempty(note), fprintf('    %s\n', note); end
    report(end + 1, :) = {"correlations", string(cs.name), string(max(n)), needc, ok}; %#ok<AGROW>
    if ~ok
        warning('run_statistics:sample_size', ['Correlation set %s: at most %d recordings with a score and %d covariate ' ...
            'column(s): not testable (needs the covariates + 4 = %d); it will have no rows'], cs.name, max(n), size(Zc, 2), needc);
    elseif min(n) < needc
        fprintf('    %d of its %d scores have fewer than %d recordings: not tested\n', nnz(n < needc), numel(n), needc);
    end
end
end

function report = paired_sizes(report, S, T, c, Zg, zg_names, catg)
% a paired comparison (pair_by): its pairs, the covariates its test can
% use (its own, c.covariates) and the resolution of its sign flips; a
% group x change comparison (pair_by and change): the subjects of each
% group with both recordings, and S.covariates, as permu_ttest_permu_corr_BNS
try
    [~, U] = evalc('comparison_units(T, c, S.exchangeability_blocks, S.id_column)');
catch err
    warning('run_statistics:sample_size', 'Comparison %s: %s', c.name, err.message);
    return
end
if strcmp(U.kind, 'paired')
    cv = {};
    if isfield(c, 'covariates') && ~isempty(c.covariates), cv = available(T, c.covariates, c.name, S); end
    Zr = zeros(height(T), 0);  rn = {};
    if ~isempty(cv), [Zr, rn] = covariate_matrix(T, cv, catg); end
    grp = [];
else
    Zr = Zg;  rn = zg_names;  grp = double(U.isA);
end
[Zu, un] = unit_covariates(U, Zr, rn);
note = '';
if U.n_units >= 2, [Zu, un, note] = usable_covariates(Zu, un, c.name, grp); end
okr = all(~isnan(Zu), 2);
if ~isempty(U.unpaired)
    fprintf('  comparison %s: %d subject(s) with a recording on one side only, left out: %s\n', c.name, ...
        numel(U.unpaired), strjoin(U.unpaired(1:min(10, end)), ', '));
end
if strcmp(U.kind, 'paired')
    n = nnz(okr);
    need = max(3, size(Zu, 2) + 3);
    ok = n >= need;
    fprintf('  comparison %s (paired by %s): %d pairs, %d covariate column(s) (%s)%s\n', c.name, c.pair_by, n, ...
        size(Zu, 2), list_or_none(un), verdict(ok));
    if ~isempty(note), fprintf('    %s\n', note); end
    if ok && 2 ^ n - 1 <= S.n_perm
        fprintf(['    all 2^%d = %d sign patterns are drawn (exact test); the smallest p possible is 2 / 2^%d = ' ...
            '%.4g\n'], n, 2 ^ n, n, 2 / 2 ^ n);
    end
    if ok && 2 / 2 ^ n > 0.05
        warning('run_statistics:paired_draws', ['Comparison %s: %d pairs, so no sign-flip p can be below 2 / 2^%d ' ...
            '= %.3f: nothing can be significant at 0.05 (6 pairs at least)'], c.name, n, n, 2 / 2 ^ n);
    end
    report(end + 1, :) = {"comparison", string(c.name), sprintf('%d pairs', n), need, ok};
    if ~ok
        warning('run_statistics:sample_size', ['Comparison %s: %d pairs with %d covariate column(s): not ' ...
            'testable (needs the covariates + 3, and 3 at least); its rows will be NaN'], c.name, n, size(Zu, 2), need);
    end
    return
end
nA = nnz(U.isA & okr);  nB = nnz(~U.isA & okr);
need = size(Zu, 2) + 4;
ok = nA >= 2 && nB >= 2 && nA + nB >= need;
fprintf('  comparison %s (change of each subject, paired by %s): %d and %d subjects, %d covariate column(s) (%s)%s\n', ...
    c.name, c.pair_by, nA, nB, size(Zu, 2), list_or_none(un), verdict(ok));
if ~isempty(note), fprintf('    %s\n', note); end
report(end + 1, :) = {"comparison", string(c.name), sprintf('%d + %d', nA, nB), need, ok};
if ~ok
    warning('run_statistics:sample_size', ['Comparison %s: %d and %d subjects with both recordings and %d ' ...
        'covariate column(s): not testable (needs at least 2 per group and %d in all, the covariates + 4); ' ...
        'its rows will be NaN'], c.name, nA, nB, size(Zu, 2), need);
end
end

function covs = available(T, covs, what, S)
% the covariates in the table; those the pipeline makes later with these
% settings (made_later) and not yet there are not counted (a note), any
% other absent one is named in a warning (its tests will fail)
covs = cellstr(covs);
absent = setdiff(covs, T.Properties.VariableNames, 'stable');
if isempty(absent), return; end
later = absent(ismember(absent, made_later(S)));
if ~isempty(later)
    fprintf('  %s: covariate(s) %s made later by the pipeline (spectral profile or IAF): not counted here\n', ...
        what, strjoin(later, ', '));
end
other = setdiff(absent, later, 'stable');
if ~isempty(other)
    off = intersect(other, spectral_profile_measures(), 'stable');
    hint = '';
    if ~isempty(off), hint = sprintf(' (%s: measures of the spectral profile, made only with S.spectral_profile = true)', strjoin(off, ', ')); end
    warning('run_statistics:sample_size', '%s: covariate(s) %s not in the subject table%s', what, strjoin(other, ', '), hint);
end
covs = setdiff(covs, absent, 'stable');
end

function m = made_later(S)
% the covariates the pipeline makes with these settings: the measures of the
% spectral profile (S.spectral_profile), the IAF of stage 1 (bands anchored on it)
m = {};
if S.spectral_profile, m = spectral_profile_measures(); end
if isfield(S, 'iaf_used') && S.iaf_used, m = [m, {'IAF', 'IAF_PAF', 'IAF_CoG', 'IAF_IRASA', 'IAF_specparam'}]; end
end

function categorical_warning(T, S, catg)
% numeric covariates with 3 to 5 distinct whole values, not declared
% categorical: probably codes (site, scanner) entered as one straight line
c = cellstr(S.covariates);
for f = {'correlations', 'covariate_sets'}
    for k = 1:numel(S.(f{1})), c = [c, cellstr(S.(f{1})(k).covariates)]; end %#ok<AGROW>
end
c = setdiff(intersect(unique(c), T.Properties.VariableNames), catg);
odd = strings(0);
for v = reshape(string(c), 1, [])
    x = T.(v);
    if ~isnumeric(x), continue; end
    x = x(~isnan(x));
    u = unique(x);
    if numel(u) >= 3 && numel(u) <= 5 && all(u == round(u))
        odd(end + 1) = sprintf('%s (%s)', v, strjoin(string(u'), ', ')); %#ok<AGROW>
    end
end
if ~isempty(odd)
    warning('check_sample_sizes:categorical', ['Numeric covariate(s) with 3 to 5 distinct whole values: %s. ' ...
        'Each enters the model as one straight line; if it codes categories (a site, a scanner), name it in ' ...
        'S.categorical_covariates (one indicator per value but the first)'], strjoin(odd, '; '));
end
end

function s = verdict(ok)
if ok, s = ''; else, s = ': NOT TESTABLE'; end
end

function skipped_bands(S, T, ids, skipped)
% the recordings left out of a band anchored on the IAF, per group of every comparison
skipped(ismissing(skipped)) = "";
b = " " + strtrim(skipped(:)) + " ";
bands = unique(split(strjoin(strtrim(skipped(skipped ~= "")), " "), " "));
bands = bands(bands ~= "");
for i = 1:numel(bands)
    out = ids(contains(b, " " + bands(i) + " "));
    o = ismember(T.(S.id_column), out);
    parts = strings(0, 1);
    for k = 1:numel(S.comparisons)
        c = S.comparisons(k);
        try
            inA = select_subjects(T, c.A);  inB = select_subjects(T, c.B);
        catch
            continue
        end
        parts(end + 1) = sprintf('%s: %d of %d and %d of %d', c.name, nnz(o & inA), nnz(inA), ...
            nnz(o & inB), nnz(inB)); %#ok<AGROW>
    end
    g = '';
    if ~isempty(parts), g = sprintf(' (%s)', strjoin(parts, '; ')); end
    warning('run_statistics:bands_skipped', ['Band %s: left out of %d recording(s), its edges not fitting their ' ...
        'IAF (stage1_summary.csv, bands_skipped)%s. A group losing more recordings than the other is ' ...
        'selected by its IAF'], bands(i), numel(out), g);
end
end

function h = score_leverage(x, Z, okc, S)
% the largest leverage of a score with the covariates, and the cut-off
% 3 p / n (empty when below it, with ranks, or with the wild bootstrap)
h = [];
if ~strcmpi(S.correlation_type, 'pearson') || ~strcmp(S.correlation_test, 'permutation'), return; end
use = ~isnan(x) & okc;
D = [ones(nnz(use), 1), Z(use, :), x(use)];
[n, p] = size(D);
if n <= p + 1, return; end
[Q, ~] = qr(D, 0);
hm = max(sum(Q .^ 2, 2));
if hm > 3 * p / n, h = [hm, 3 * p / n]; end
end

function s = list_or_none(c)
if isempty(c), s = 'none'; else, s = strjoin(c, ', '); end
end
