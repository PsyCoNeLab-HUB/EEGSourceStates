function [G, C] = permu_ttest_permu_corr_BNS(S, F, family, out_dir, opts)
%PERMU_TTEST_PERMU_CORR_BNS Group comparisons and clinical correlations of one feature family.
%   [G, C] = permu_ttest_permu_corr_BNS(S, F, family, out_dir)
%   [G, C] = permu_ttest_permu_corr_BNS(S, F, family, out_dir, opts) with
%           opts.band (the band of the features, a name of S.bands:
%           stage 4's power features are then not adjusted for the
%           spectral profile's power of that band, same_quantity),
%           opts.adjacency (states x states, true for neighbours: channels
%           or regions as states, the PSD analysis) and opts.cluster_alpha
%           also tests clusters of neighbouring states (cluster_perm_test,
%           on the permutations of each test): G and C get the columns
%           cluster, cluster_sign, cluster_size, cluster_mass, cluster_p;
%           opts.cluster_units (logical, one per state of the adjacency):
%           only these enter clusters, the others get cluster 0 (the PSD's
%           channels missing from some recordings, S.psd.channel_share);
%           opts.ids: the order of the recordings (the rows the
%           permutations draw from); by default their order in F, which a
%           recording without a value for the first state changes (the
%           tests stay valid, their random draws are others)
%   F       long table (id, feature, state, value) built by one of the five
%           analysis functions (permu_ttest_permu_corr_*_multcomp_BNS,
%           static_*_stats_permu); state 0 = a feature without states.
%           Optional columns covariate and covariate_name: a covariate of
%           that feature only (e.g. its value in stationary surrogates,
%           surrogate_variability), the same for every state of a subject,
%           added to the covariates of its group comparisons and
%           correlations; covariate_name "" = none
%   family  name used in the output files, e.g. 'microfeatures_smoothed'
%   The statistics:
%   - subjects joined to the table by ID; groups and subgroups
%     defined on the table (S.comparisons), not by fixed indices;
%   - group comparison of every feature and state (perm_ancova_maxT):
%     Welch t without covariates, ANCOVA with the Welch-type G statistic
%     (each group's residual variance on its own) with covariates
%     (S.covariates); its null from Freedman-Lane permutations
%     (S.group_test 'permutation', the default) or from random signs of
%     the residuals of the model without the group ('sign_flip', PALM's
%     -ise);
%     each statistic converted to z with its own Welch-Satterthwaite or
%     Aspin-Welch degrees of freedom in the data and in every permutation,
%     as PALM does (t_to_z), and the max-statistic across the states of a
%     feature. The covariates are in the model, not regressed out within
%     each group, which would remove the group difference itself.
%     With exchangeability blocks (S.exchangeability_blocks, a column of
%     the table such as the site): permutations within blocks and the
%     compared groups crossed with the blocks as variance groups of G
%     (perm_ancova_maxT; PALM's -eb and -vg); the correlations' permutations
%     within blocks too (perm_partial_corr_maxT);
%   - paired comparisons (a comparison with pair_by, the column naming each
%     recording's subject; comparison_units): the A and B recordings of
%     each subject, the one-sample t of their differences A - B with
%     random sign flips, one per subject and draw (exhaustive when
%     2^n - 1 <= S.n_perm), the comparison's own covariates (none by
%     default: the exact test; unit_covariates: one equal in both
%     recordings as its centred value, one that changes as its difference,
%     not centred, so the change is the one at no change of the covariate)
%     by Freedman-Lane sign flips, labelled approximate (perm_paired_maxT);
%     g = g_av and d_z;
%     N_A = N_B = the number of pairs, mean_A and mean_B over the pairs;
%   - group x change comparisons (pair_by and change = {C1, C0}): each
%     subject's change from its C0 to its C1 recording, compared between
%     groups A and B as above (perm_ancova_maxT on the changes, S.covariates
%     as values or changes, unit_covariates);
%     PERMUTOOLS (permuttest2, permucorr, booteffectsize) is not used: with
%     missing values ('rows','all') its permuted statistics keep the counts
%     and means of the unpermuted data (in a null simulation half of the
%     correlations had p < 0.05), and a constant feature gets the smallest
%     possible p; with 'rows','complete' a subject missing one state is
%     dropped from every state. The tests here drop missing values per
%     state and give NaN when a statistic is undefined;
%   - covariates: text columns (e.g. sex), and numeric columns named in
%     S.categorical_covariates (e.g. a site coded 1, 2, 3), coded as
%     indicators; within each comparison or correlation set, a covariate
%     that is missing for every subject, constant, collinear, or (in a
%     comparison) of a single value in one group that the other group
%     (almost) never has is left out, with a warning (usable_covariates),
%     and the covariates actually used are written in every row; a
%     covariate is not used for its own measure (a feature named as the
%     covariate, e.g. alpha_pw_post of the family 'spectral' when it is in
%     S.covariates; IAF, IAF_cov and the IAF_PAF or IAF_CoG that the IAF
%     is, S.iaf.measure, count as one measure), nor for the same quantity
%     measured otherwise (same_quantity: alpha power for the power of a
%     band covering alpha, opts.band giving the band of stage 4's power
%     features, the IAF for an alpha frequency, ...), with a message:
%     adjusted for itself, the model fits perfectly and the test means
%     nothing, and adjusted for the same quantity it tests a residual;
%   - each group's mean and SD of the raw values (mean_A, sd_A, mean_B,
%     sd_B, on the subjects of the test; diff = mean_A - mean_B without
%     covariates, the adjusted difference with them);
%   - the effect size of the difference tested, with a bootstrap CI, on
%     the subjects of the test: g, Hedges' g without covariates, the
%     adjusted g with them (the adjusted difference over the pooled SD of
%     the raw values, Hedges' J; perm_ancova_maxT); g_unadjusted, Hedges'
%     g of the raw values, and its CI;
%   - correlations with clinical scores (S.correlations: columns chosen by
%     regular expression, subjects by condition, e.g. patients only):
%     Pearson or Spearman correlation (S.correlation_type), or partial
%     correlation (covariates removed from feature and score), tested with
%     the slope over its HC3 standard error and a restricted wild
%     bootstrap (S.correlation_test 'wild_bootstrap', the default) or
%     permutations ('permutation'; with covariates, of the score
%     residualised on them: Smith; perm_partial_corr_maxT),
%     StatisticalTest naming the type and the test; zeros treated as
%     missing only where asked; S.covariate_sets re-run a correlation set
%     with more covariates;
%   - features constant across all subjects are not tested; every other
%     test is written, with its N; the family (this feature
%     family and one comparison or correlation set) tested as a whole on
%     the permutations its tests share: each test's |z| (the group
%     comparison's or the correlation's statistic as the |z| of the same
%     tail probability on its degrees of freedom: t_to_z, PALM's palm_gtoz),
%     and the largest over the family compared with the largest of each
%     permutation (max-statistic, Westfall-Young): p_maxT_family (each
%     test, family-wise over the family, step-down: stepdown_maxT) and
%     family_p (the smallest, the family as a whole); Benjamini-Hochberg q within the family
%     (q_fdr, a description); run_statistics then selects families and
%     decides (family_adjust: p_bb, significant); seeds fixed;
%     figures closed after saving, old figures and tables of the
%     family removed first (a family that fails, or no longer has a
%     comparison or correlation set, leaves no table of an earlier run);
%     a figure that fails is a warning, and the family keeps its tables and
%     tests (S.stop_on_error: the error).
%   Writes <family>_group_comparison.csv/.xlsx and <family>_correlations.csv/.xlsx
%   in out_dir; figures of the results with p_maxT_family <= alpha (the
%   tests that can be significant) in out_dir/figures (family_figure_name;
%   the p in their titles is the family-wise p, and run_statistics removes,
%   after the adjustment over families, those of the tests that are not
%   significant):
%   box plots, each group in its own colour (the same colour for a group
%   name in every figure) with its subjects' values and n; scatter plots
%   with one panel per comparison of S.comparisons (e.g. patients and
%   controls, or two subgroups of patients), each group's points in
%   its colour and marker with its least-squares line, n and raw r (of
%   S.correlation_type) in the legend, the subjects the correlation was
%   tested in marked (a dashed line when they are the panel's two groups
%   together), the same axes in every panel, and the tested r (partial with
%   covariates; Spearman's when S.correlation_type is 'spearman'), the
%   family-wise p, tested subjects and covariates in the title; a
%   group not tested whose values on the scale are all the same (controls
%   scored 0 on a symptom scale) is not drawn, a line under the axis label
%   says so. The panels show raw values;
%   the r tested is partial (covariates removed from feature and score).
%   S.statistical_analysis = false (features only): F is written to
%   out_dir/features_<family>.csv (id, feature, state, value, and the
%   covariate columns when F has them) and nothing is tested: G and C are
%   empty, no table of the tests and no figure (those of an earlier run of
%   the family are removed), the subject table is not read.
if nargin < 5, opts = struct(); end
if ~isfolder(out_dir), mkdir(out_dir); end
for stem = string(family) + ["_group_comparison", "_correlations"]   % none left from an earlier run: a family
    for ext = [".csv", ".xlsx"]                                     % that fails, or no longer has comparisons
        if isfile(fullfile(out_dir, stem + ext)), delete(fullfile(out_dir, stem + ext)); end   % or sets, has no
    end                                                             % tables, not an old one
end
features_only = isfield(S, 'statistical_analysis') && ~S.statistical_analysis;
fig_dir = fullfile(out_dir, 'figures');
if S.figures || features_only
    for f = [dir(fullfile(fig_dir, [family '_*.png'])); dir(fullfile(fig_dir, 'within_family', [family '_*.png']))]'
        delete(fullfile(f.folder, f.name));        % none left from an earlier run (within_family:
    end                                            % S.figures_within_family, prune_family_figures)
end
if features_only
    G = table();  C = table();
    file = fullfile(out_dir, ['features_' char(family) '.csv']);
    writetable(F, file);
    fprintf('%s: features only (S.statistical_analysis = false), %d recordings, %d features -> %s\n', ...
        family, numel(unique(string(F.id))), numel(unique(string(F.feature))), file);
    return
end
features_file = fullfile(out_dir, ['features_' char(family) '.csv']);   % none left from a features-only run
if isfile(features_file), delete(features_file); end
T = read_subject_table(S);
ids = unique(string(F.id), 'stable');
if isfield(opts, 'ids') && ~isempty(opts.ids)   % the caller's order, whatever values are missing
    o_ids = string(opts.ids(:));
    ids = [o_ids(ismember(o_ids, ids)); ids(~ismember(ids, o_ids))];
end
[ok, row] = ismember(ids, T.(S.id_column));
if ~all(ok)
    error('permu:join', 'Subjects with EEG features but no row in the subject table: %s', strjoin(ids(~ok), ', '));
end
T = T(row, :);
feats = unique(F.feature, 'stable');
Y_all = containers.Map();
for f = feats'
    Y = feature_matrix(F, ids, f);
    v = Y(~isnan(Y));
    if isempty(v) || all(v == v(1)), continue; end   % constant for everyone (e.g. OrgTM diagonal)
    Y_all(char(f)) = Y;
end
feats = string(Y_all.keys)';
feats = feats(ismember(feats, unique(F.feature, 'stable')));
[~, order] = ismember(feats, unique(F.feature, 'stable'));
[~, s] = sort(order);  feats = feats(s);            % keep the order of F
Zf_all = feature_covariates(F, ids, feats);         % covariates of one feature (optional)
clusters = isfield(opts, 'adjacency') && ~isempty(opts.adjacency);
if S.figures && ~isfolder(fig_dir), mkdir(fig_dir); end

%% Group comparisons
G = {};
[Zg, zg_names] = covariate_matrix(T, S.covariates, categorical_list(S));
own_notes = strings(0);
blocks = '';
if isfield(S, 'exchangeability_blocks'), blocks = S.exchangeability_blocks; end
paired_any = any(arrayfun(@(c) strcmp(comparison_kind(c), 'paired'), S.comparisons));
for k = 1:numel(S.comparisons)
    cmp = S.comparisons(k);
    kind = comparison_kind(cmp);
    if strcmp(kind, 'groups')
        inA = select_subjects(T, cmp.A);
        inB = select_subjects(T, cmp.B);
        if any(inA & inB), error('permu:comparison', '%s: subjects in both groups', cmp.name); end
        if nnz(inA) < 2 || nnz(inB) < 2
            warning('permu:comparison', '%s: %d and %d subjects, skipped', cmp.name, nnz(inA), nnz(inB));
            continue
        end
    end
    U = comparison_units(T, cmp, blocks, S.id_column);
    if strcmp(kind, 'paired') && U.n_units < 3
        warning('permu:comparison', '%s: %d pairs, skipped', cmp.name, U.n_units);
        continue
    elseif strcmp(kind, 'change') && (nnz(U.isA) < 2 || nnz(~U.isA) < 2)
        warning('permu:comparison', '%s: %d and %d subjects with both recordings, skipped', cmp.name, ...
            nnz(U.isA), nnz(~U.isA));
        continue
    end
    if strcmp(kind, 'paired')                     % its own covariates (none by default: the exact test)
        [Zr, rn] = covariate_matrix(T, comparison_covariates(cmp), categorical_list(S));
        grp = [];
    else
        Zr = Zg;  rn = zg_names;
        grp = double(U.isA);
    end
    [Zu, un] = unit_covariates(U, Zr, rn);
    [Z, names] = usable_covariates(Zu, un, cmp.name, grp);
    first = numel(G) + 1;  fnull = [];            % the family's |z| in each permutation
    for f = feats'
        Y = Y_all(char(f));
        own = own_covariates(f, names, S, opts);     % not adjusted for itself
        [Zf, names_f] = deal(Z(:, ~own), names(~own));
        own_notes = [own_notes, f + " (" + string(names(own)) + ")"]; %#ok<AGROW>
        if isKey(Zf_all, char(f))                   % the feature's own covariate
            zf = Zf_all(char(f));
            [zu, zn] = unit_covariates(U, zf.z, {zf.name});
            [Zf, names_f] = usable_covariates([Zf, zu], [names_f, zn], cmp.name + ": " + f, grp);
        end
        po = struct('n_perm', S.n_perm, 'seed', S.seed, 'n_boot', 2000, 'null', S.group_test, 'blocks', U.blocks, ...
            'centre', ~endsWith(string(names_f), " (change)"));   % paired: changes not centred
        test = test_name(S, U, cmp, names_f, blocks);
        switch kind
            case 'paired'
                [R, D] = perm_paired_maxT(Y(U.row1, :), Y(U.row0, :), Zf, po);
            case 'change'
                [R, D] = perm_ancova_maxT(Y(U.row1, :) - Y(U.row0, :), U.isA, Zf, po);
            otherwise
                [R, D] = perm_ancova_maxT(Y(U.rows, :), U.isA, Zf, po);
        end
        [fnull, z_obs] = add_to_family_null(fnull, D);
        cols = {'state', 'diff', 't', 'df', 'p_unc', 'p_maxT', 'g', 'g_ci_low', 'g_ci_high', 'g_unadjusted', ...
            'g_unadjusted_ci_low', 'g_unadjusted_ci_high', 'nB', 'nA', 'meanB', 'sdB', 'meanA', 'sdA'};
        if paired_any                               % d_z: paired comparisons only (NaN for the others)
            if ~ismember('d_z', R.Properties.VariableNames), R.d_z = nan(height(R), 1); end
            cols{end + 1} = 'd_z'; %#ok<AGROW>
        end
        R = R(:, cols);
        R.z_family = z_obs(:);
        R = renamevars(R, {'nB', 'nA', 'meanB', 'sdB', 'meanA', 'sdA'}, ...
            {'N_A', 'N_B', 'mean_A', 'sd_A', 'mean_B', 'sd_B'});   % perm_ancova_maxT's B is comparison A
        if clusters, R = [R, cluster_columns(D, F, f, opts)]; end %#ok<AGROW>
        R = addvars(R, repmat(string(cmp.name), height(R), 1), repmat(f, height(R), 1), repmat(test, height(R), 1), ...
            'Before', 1, 'NewVariableNames', {'Comparison', 'Parameter', 'StatisticalTest'});
        R.state(:) = state_numbers(F, f, height(R));
        G{end + 1} = R; %#ok<AGROW>
    end
    G(first:end) = family_wise(G(first:end), fnull);
end
if ~isempty(G)
    G = vertcat(G{:});
    G.q_fdr = nan(height(G), 1);
    for c = unique(G.Comparison)'
        m = G.Comparison == c;
        G.q_fdr(m) = fdr_bh(G.p_unc(m));
    end
    G = addvars(G, repmat(string(family), height(G), 1), 'Before', 1, 'NewVariableNames', 'Family');
    write_both(G, fullfile(out_dir, [family '_group_comparison']));
else
    G = table();
end

%% Correlations with clinical scores
sets = struct('name', {}, 'columns', {}, 'subjects', {}, 'covariates', {}, 'zero_as_missing', {});
for k = 1:numel(S.correlations), sets(end + 1) = S.correlations(k); end %#ok<AGROW>
for k = 1:numel(S.covariate_sets)             % correlation sets with more covariates
    cs = S.covariate_sets(k);
    base = S.correlations(strcmp({S.correlations.name}, cs.correlations));
    if isempty(base), warning('permu:covset', 'Covariate set %s: no correlation set %s', cs.name, cs.correlations); continue; end
    base.name = cs.name;
    base.covariates = cs.covariates;
    if isfield(cs, 'columns') && ~isempty(cs.columns), base.columns = cs.columns; end
    absent = setdiff(base.covariates, T.Properties.VariableNames);
    if ~isempty(absent)
        warning('permu:covset', 'Covariate set %s skipped: no column %s in the subject table', cs.name, strjoin(absent, ', '));
        continue
    end
    sets(end + 1) = base; %#ok<AGROW>
end
C = {};
for k = 1:numel(sets)
    cs = sets(k);
    scales = set_scales(T, cs.columns, cs.covariates, S);   % joined measures only when named exactly
    text = scales(~arrayfun(@(c) isnumeric(T.(c)), scales));
    if ~isempty(text)                              % e.g. scores read as text ("12,5", "n/a")
        warning('permu:scale_text', ['Correlation set %s: column(s) %s match its columns but are not numeric ' ...
            '(text in the subject table): not tested. Write them as numbers, missing values empty'], ...
            cs.name, strjoin(text, ', '));
    end
    scales = setdiff(scales, text, 'stable');
    if isempty(scales), continue; end
    insub = select_subjects(T, cs.subjects);
    repeated_subjects(S, T, insub, cs.name);
    cblocks = [];
    if ~isempty(blocks)                           % permutations within blocks (perm_partial_corr_maxT)
        v = strtrim(string(T.(blocks)(insub)));
        if any(ismissing(v) | v == "")
            error('permu:blocks', 'Correlation set %s: recordings without an exchangeability block (column %s)', ...
                cs.name, blocks);
        end
        [~, ~, cblocks] = unique(v);
    end
    [Zc, zc_names] = covariate_matrix(T(insub, :), cs.covariates, categorical_list(S));
    [Zc, zc_names] = usable_covariates(Zc, zc_names, cs.name, []);
    Ck = {};  fnull = [];                        % the family's |z| in each permutation
    skipped = strings(0, 1);                       % scales with too few subjects (said, not silent)
    for f = feats'
        Y = Y_all(char(f));
        Y = Y(insub, :);
        own = own_covariates(f, zc_names, S, opts);  % not adjusted for itself
        [Zf, names_f] = deal(Zc(:, ~own), zc_names(~own));
        own_notes = [own_notes, f + " (" + string(zc_names(own)) + ")"]; %#ok<AGROW>
        if isKey(Zf_all, char(f))                   % the feature's own covariate
            zf = Zf_all(char(f));
            [Zf, names_f] = usable_covariates([Zf, zf.z(insub)], [names_f, {zf.name}], cs.name + ": " + f, []);
        end
        for sc = scales
            x = double(T.(sc)(insub));
            if cs.zero_as_missing, x(x == 0) = NaN; end
            if nnz(~isnan(x)) < 4 + size(Zf, 2)
                skipped(end + 1) = sc + " (" + nnz(~isnan(x)) + " subjects)"; %#ok<AGROW>
                continue
            end
            po = struct('n_perm', S.n_perm, 'seed', S.seed, 'type', S.correlation_type, 'method', S.correlation_test, ...
                'blocks', cblocks);
            [R, D] = perm_partial_corr_maxT(Y, x, Zf, po);
            [fnull, z_obs] = add_to_family_null(fnull, D);
            R.z_family = z_obs(:);
            if clusters, R = [R, cluster_columns(D, F, f, opts)]; end %#ok<AGROW>
            R = addvars(R, repmat(string(list_or_none(names_f)), height(R), 1), repmat(f, height(R), 1), ...
                repmat(sc, height(R), 1), repmat(correlation_test(S, ~isempty(Zf)), height(R), 1), ...
                'Before', 1, 'NewVariableNames', {'Covariates', 'Parameter', 'Scale', 'StatisticalTest'});
            R.state(:) = state_numbers(F, f, height(R));
            Ck{end + 1} = R; %#ok<AGROW>
        end
    end
    skipped = unique(skipped, 'stable');
    if ~isempty(skipped)
        fprintf(2, 'Correlation set %s, %s: not tested, fewer than 4 + %d covariate(s) subjects with a value: %s\n', ...
            cs.name, family, size(Zc, 2), strjoin(skipped, ', '));
    end
    if isempty(Ck), continue; end
    Ck = family_wise(Ck, fnull);
    Ck = vertcat(Ck{:});
    Ck.q_fdr = fdr_bh(Ck.p_unc);
    Ck = addvars(Ck, repmat(string(cs.name), height(Ck), 1), 'Before', 1, 'NewVariableNames', 'CorrelationSet');
    C{end + 1} = Ck; %#ok<AGROW>
end
if ~isempty(C)
    C = vertcat(C{:});
    C = addvars(C, repmat(string(family), height(C), 1), 'Before', 1, 'NewVariableNames', 'Family');
    write_both(C, fullfile(out_dir, [family '_correlations']));
else
    C = table();
end

if ~isempty(own_notes)
    fprintf('%s: a covariate is not used for its own measure: %s\n', family, strjoin(unique(own_notes, 'stable'), ', '));
end

%% Figures of the results with a family-wise p <= alpha (closed after saving)
if ~S.figures, return; end
try                                     % a failing figure keeps the family's tables and tests
    P = figure_groups(S, T);
    if ~isempty(G)
        for i = find(G.p_maxT_family <= S.alpha)'
            kc = find(strcmp({S.comparisons.name}, G.Comparison(i)), 1);
            gk = P([P.comparison] == kc);
            Y = Y_all(char(G.Parameter(i)));
            col = find(state_numbers(F, G.Parameter(i), size(Y, 2)) == G.state(i));
            [vals, ylab] = figure_values(S, T, kc, Y(:, col), gk, G.Parameter(i));
            fig = figure('Visible', 'off', 'Color', 'w');
            ax = axes(fig);  hold(ax, 'on');
            xt = strings(1, 2);
            if numel(vals) == 3                       % paired: a line per subject between its two recordings
                plot(ax, [1 2], vals{3}', '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
            end
            for j = 1:2
                y = vals{j};  y = y(~isnan(y));  n = numel(y);
                xt(j) = sprintf('%s (n = %d)', gk(j).name, n);
                boxchart(ax, repmat(j, n, 1), y, 'BoxFaceColor', gk(j).colour, 'WhiskerLineColor', gk(j).colour, ...
                    'MarkerStyle', 'none', 'BoxWidth', 0.5);
                if numel(vals) == 3                   % paired: the points on their lines
                    scatter(ax, repmat(j, n, 1), y, 22, gk(j).colour, gk(j).marker, 'filled', 'MarkerFaceAlpha', 0.75);
                else
                    swarmchart(ax, repmat(j, n, 1), y, 22, gk(j).colour, gk(j).marker, 'filled', ...
                        'MarkerFaceAlpha', 0.75, 'XJitterWidth', 0.35);
                end
            end
            set(ax, 'XTick', 1:2, 'XTickLabel', xt, 'TickLabelInterpreter', 'none');
            xlim(ax, [0.4 2.6]);
            ylabel(ax, ylab, 'Interpreter', 'none');
            title(ax, sprintf('%s%s: %s, g = %.2f, family-wise p = %.4f', G.Parameter(i), state_text(G.state(i)), ...
                G.Comparison(i), G.g(i), G.p_maxT_family(i)), 'Interpreter', 'none');
            exportgraphics(fig, fullfile(fig_dir, family_figure_name(G, i)));
            close(fig);
        end
    end
    if ~isempty(C)
        for i = find(C.p_maxT_family <= S.alpha)'
            cs = sets(strcmp({sets.name}, C.CorrelationSet(i)));
            Y = Y_all(char(C.Parameter(i)));
            col = find(state_numbers(F, C.Parameter(i), size(Y, 2)) == C.state(i));
            x = double(T.(C.Scale(i)));
            if cs.zero_as_missing, x(x == 0) = NaN; end
            y = Y(:, col);
            has = ~isnan(x) & ~isnan(y);
            tested = select_subjects(T, cs.subjects) & has;
            nc = max(1, numel(S.comparisons));
            fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 470 * nc 430]);
            tl = tiledlayout(fig, 1, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
            axs = gobjects(1, nc);
            for k = 1:nc
                ax = nexttile(tl);  hold(ax, 'on');  axs(k) = ax;
                gk = P([P.comparison] == k);
                if isempty(gk)                                  % no comparisons: the tested subjects alone
                    gk = struct('name', "tested", 'spec', {cs.subjects}, 'in', tested, 'colour', [0.3 0.3 0.3], ...
                        'marker', 'o', 'comparison', 1);
                end
                h = gobjects(0);  lab = strings(0);  is_tested = false;  notes = strings(0);
                drawn = false(numel(gk), 1);
                for j = 1:numel(gk)
                    m = gk(j).in & has;
                    same = isequal(m, tested);
                    if ~same && nnz(m) > 1 && all(x(m) == x(find(m, 1)))   % no spread on the scale: not drawn
                        notes(end + 1) = sprintf('%s: all %d at %g, not shown', gk(j).name, nnz(m), x(find(m, 1))); %#ok<AGROW>
                        continue
                    end
                    drawn(j) = true;
                    h(end + 1) = scatter(ax, x(m), y(m), 30, gk(j).colour, gk(j).marker, 'filled', 'MarkerFaceAlpha', 0.75); %#ok<AGROW>
                    is_tested = is_tested || same;
                    lab(end + 1) = group_label(gk(j).name, x(m), y(m), same, S.correlation_type); %#ok<AGROW>
                    fit_line(ax, x(m), y(m), gk(j).colour, '-');
                end
                shown = false(size(has));
                for j = find(drawn)', shown = shown | (gk(j).in & has); end
                if ~is_tested && isequal(shown, tested)         % the tested subjects are the panel's groups together
                    h(end + 1) = fit_line(ax, x(tested), y(tested), [0 0 0], '--'); %#ok<AGROW>
                    lab(end + 1) = group_label("all tested", x(tested), y(tested), true, S.correlation_type); %#ok<AGROW>
                end
                legend(ax, h, lab, 'Location', 'best', 'Interpreter', 'none', 'FontSize', 8);
                if k <= numel(S.comparisons), title(ax, S.comparisons(k).name, 'Interpreter', 'none'); end
                xlabel(ax, [string(C.Scale(i)), notes], 'Interpreter', 'none');   % notes: groups not drawn
                ylabel(ax, C.Parameter(i), 'Interpreter', 'none');
            end
            linkaxes(axs, 'xy');
            rname = r_name(S.correlation_type);
            if C.Covariates(i) ~= "none", rname = "partial " + rname; end
            title(tl, sprintf('%s%s: %s = %.2f, family-wise p = %.4f (tested in %s; covariates: %s)', ...
                C.CorrelationSet(i), state_text(C.state(i)), rname, C.r(i), C.p_maxT_family(i), describe_subjects(cs.subjects, P), ...
                C.Covariates(i)), 'Interpreter', 'none', 'FontSize', 10);
            exportgraphics(fig, fullfile(fig_dir, family_figure_name(C, i)));
            close(fig);
        end
    end
catch err
    if isfield(S, 'stop_on_error') && S.stop_on_error, rethrow(err); end
    warning('permu_ttest_permu_corr_BNS:figures', '%s: figures not made (tables and tests kept): %s', ...
        family, err.message);
end
end

function [fnull, z_obs] = add_to_family_null(fnull, D)
% the tests of one feature (D of perm_ancova_maxT, perm_paired_maxT or
% perm_partial_corr_maxT, on the permutations every test of the family
% shares) added as columns to the family's |z| in each permutation (fnull
% empty: the first feature, as many permutations as D has: n_perm, or the
% 2^n - 1 sign patterns of an exhaustive paired test; NaN: a test not
% done); z_obs: their |z| in the data (t_to_z; perm_ancova_maxT gives z
% already, with df Inf), in the order of the rows of the feature's table
z_obs = abs(t_to_z(D.t_obs, D.df));
fnull = [fnull, abs(t_to_z(D.T, repmat(D.df, size(D.T, 1), 1)))];
end

function Rs = family_wise(Rs, fnull)
% p_maxT_family of every test of a family (the result tables Rs of its
% features, each with z_family, in the order of the columns of fnull), from
% the family's |z| in each permutation: step-down max-T (stepdown_maxT;
% Westfall & Young 1993): the most significant test against
% the family's largest |z| in each permutation (one plus the permutations
% at least as large, over n_perm + 1), each next one against the largest
% over the tests not more significant, the p kept in the order of the |z|.
% family_p, the same for every row: the smallest of them, the p of the
% family as a whole (its largest |z| against the permutations' largest),
% the single-step max-statistic's: as PERMUTOOLS' permuttest2 computes it
% with 'correct' true (Crosse et al. 2024; permuttest2.m lines 208-221) and
% FieldTrip's ft_statistics_montecarlo with correctm 'max' (lines
% 347-352), validated against permuttest2 in docs/validation.md
% ("Multiple testing: the max-statistic family test")
z = cell2mat(cellfun(@(R) R.z_family, Rs(:), 'UniformOutput', false));
p = nan(size(z));
if ~isempty(z), p = reshape(stepdown_maxT(z, fnull), size(z)); end
fp = min(p, [], 'omitnan');
if isempty(fp), fp = NaN; end
i0 = 0;
for i = 1:numel(Rs)
    m = height(Rs{i});
    Rs{i}.p_maxT_family = p(i0 + (1:m));
    Rs{i}.family_p = repmat(fp, m, 1);
    Rs{i}.z_family = [];
    i0 = i0 + m;
end
end

function Cl = cluster_columns(D, F, f, opts)
% the cluster test of one feature's states (cluster_perm_test), with the
% adjacency of its states (the state numbers index opts.adjacency)
st = unique(F.state(F.feature == f));
st = st(1:min(numel(D.t_obs), end));
t = D.t_obs;  T = D.T;
if isfield(opts, 'cluster_units') && ~isempty(opts.cluster_units)   % the others: not tested (NaN)
    out = ~opts.cluster_units(st);
    t(out) = NaN;  T(:, out) = NaN;
end
Cl = cluster_perm_test(t, T, D.df, opts.adjacency(st, st), opts.cluster_alpha);
end

function P = figure_groups(S, T)
% the two groups of every comparison, named as in "A - B": their subjects, a
% colour per group name (the same in every figure; Okabe-Ito hues, distinct
% under colour blindness) and a marker per side (A circle, B triangle)
pal = [213 94 0; 0 114 178; 170 51 119; 0 158 115; 230 159 0; 86 180 233; 102 102 102] / 255;
P = struct('name', {}, 'spec', {}, 'in', {}, 'colour', {}, 'marker', {}, 'comparison', {});
seen = strings(0);
for k = 1:numel(S.comparisons)
    cmp = S.comparisons(k);
    names = split(string(cmp.name), " - ");
    if numel(names) ~= 2, names = string(cmp.name) + [" (A)"; " (B)"]; end
    specs = {cmp.A, cmp.B};  marker = {'o', '^'};
    for j = 1:2
        c = find(seen == names(j), 1);
        if isempty(c), seen(end + 1) = names(j); c = numel(seen); end %#ok<AGROW>
        P(end + 1) = struct('name', names(j), 'spec', {specs{j}}, 'in', select_subjects(T, specs{j}), ...
            'colour', pal(min(c, end), :), 'marker', marker{j}, 'comparison', k); %#ok<AGROW>
    end
end
end

function s = state_text(k)
% ', state k' in a figure title; nothing for a feature without states (0)
s = '';
if k > 0, s = sprintf(', state %d', k); end
end

function h = fit_line(ax, x, y, colour, style)
% least-squares line over the range of x (an empty line when it is undefined)
h = plot(ax, NaN, NaN, style, 'Color', colour, 'LineWidth', 1.5);
if numel(x) >= 3 && std(x) > 0
    b = [ones(numel(x), 1), x(:)] \ y(:);
    set(h, 'XData', [min(x), max(x)], 'YData', b(1) + b(2) * [min(x), max(x)]);
end
end

function s = group_label(name, x, y, tested, type)
if isempty(x), s = name + ": no values"; return; end
r = NaN;
if numel(x) >= 3 && std(x) > 0 && std(y) > 0, r = corr(x(:), y(:), 'Type', type); end
s = sprintf('%s (n = %d): raw %s = %.2f', name, numel(x), r_name(type), r);
if isnan(r), s = sprintf('%s (n = %d): %s undefined', name, numel(x), r_name(type)); end
if tested, s = s + ", tested"; end
end

function s = r_name(type)
% 'r' for Pearson, 'Spearman r' for Spearman
s = "r";
if strcmpi(type, 'spearman'), s = "Spearman r"; end
end

function s = describe_subjects(spec, P)
% a group's name when the condition is one of the comparisons' groups
for g = P
    if isequal(g.spec, spec), s = g.name; return; end
end
if isempty(spec), s = "all subjects"; return; end
s = strjoin(compose('%s %s %s', string(spec(:, 1)), string(spec(:, 2)), string(spec(:, 3))), ' and ');
end

function Y = feature_matrix(F, ids, f)
% subjects x states (one column for a feature without states)
sel = F(F.feature == f, :);
st = unique(sel.state);
[~, col] = ismember(sel.state, st);
[~, row] = ismember(string(sel.id), ids);
Y = nan(numel(ids), numel(st));
Y(sub2ind(size(Y), row, col)) = sel.value;
end

function Z = feature_covariates(F, ids, feats)
% the covariate of each feature that has one (F columns covariate and
% covariate_name): name and subjects x 1 values, the same for every state
Z = containers.Map();
if ~all(ismember({'covariate', 'covariate_name'}, F.Properties.VariableNames)), return; end
for f = feats'
    sel = F(F.feature == f, :);
    nm = unique(string(sel.covariate_name));
    nm = nm(~ismissing(nm) & nm ~= "");
    if isempty(nm), continue; end
    if numel(nm) > 1, error('permu:covariate', '%s: more than one covariate of its own (%s)', f, strjoin(nm, ', ')); end
    sel.value = sel.covariate;
    z = feature_matrix(sel, ids, f);
    if any(max(z, [], 2) > min(z, [], 2))
        error('permu:covariate', '%s: its covariate %s differs between states of a subject', f, nm);
    end
    Z(char(f)) = struct('name', char(nm), 'z', min(z, [], 2));
end
end

function st = state_numbers(F, f, n)
st = unique(F.state(F.feature == f));
st = st(1:min(n, end));
end

function own = own_covariates(f, names, S, opts)
% the covariate columns that are the feature F itself (a text covariate's
% indicators 'col=level' by their column): the same name, or both among the
% names of the IAF (IAF; IAF_cov, the IAF or the CoG without a peak; the
% IAF_PAF or IAF_CoG that the IAF is, S.iaf.measure); and the
% spectral-profile covariates that measure the same quantity
% (same_quantity; opts.band: the band of the family's features):
% adjusting alpha power for alpha power, or the alpha peak frequency for
% the IAF, leaves nothing to interpret
base = regexprep(regexprep(string(names), ' \(change\)$', ''), '=.*$', '');   % a changing covariate's
own = base == string(f);                          % difference (unit_covariates) is the covariate too
iaf = ["IAF", "IAF_cov"];
if isfield(S, 'iaf') && isfield(S.iaf, 'measure')
    if strcmpi(S.iaf.measure, 'paf'), iaf(end + 1) = "IAF_PAF"; else, iaf(end + 1) = "IAF_CoG"; end
end
if ismember(string(f), iaf), own = own | ismember(base, iaf); end
band = '';
if nargin > 3 && isfield(opts, 'band'), band = opts.band; end
own = own | ismember(base, same_quantity(f, S, band));
end

function same = same_quantity(f, S, band)
% spectral-profile covariates (spectral_profile_measures) that measure what
% the feature F measures:
% - the IAF measures: for the PSD's alpha_frequency, for an IAF measure of
%   the spectral profile, and for the windows' frequency (mean_freq of the
%   family 'window_measures') of a band covering most of 8-12 Hz;
% - the alpha power measures: for one of them, and for the power of a band
%   covering most of 8-12 Hz (at an IAF of 10 Hz): the PSD's
%   <measure>_<band>, and, with the family's band (band, a name of
%   S.bands), the static power family's logpower_<all or network> and the
%   window measures' mean_power, mean_power_back and mean_power_front;
% - the temporal high-frequency index: for the power of a band above
%   30 Hz, and for the windows' muscle index (mean_muscle); the frontopolar
%   index for the windows' eye index (mean_eye);
% - the aperiodic fit: for the PSD's exponent and offset, and for one of
%   its measures
iaf_set = ["IAF", "IAF_PAF", "IAF_CoG", "IAF_cov", "IAF_IRASA", "IAF_specparam", "alpha_cf_post"];
alpha_set = ["alpha_pw_post", "log_alpha_post", "rel_alpha_post", "alpha_peak_share", ...
    "alpha_front_post", "theta_alpha_post"];
aperiodic_set = ["exponent_all", "offset_all", "exponent_post", "fit_r2"];
f = string(f);
same = strings(1, 0);
if f == "alpha_frequency" || ismember(f, iaf_set), same = iaf_set; return; end
if ismember(f, ["exponent", "offset"]) || ismember(f, aperiodic_set), same = aperiodic_set; return; end
if ismember(f, alpha_set), same = alpha_set; return; end
if f == "mean_muscle", same = "hf_temporal"; return; end
if f == "mean_eye", same = "eye_frontopolar"; return; end
if ~isfield(S, 'iaf'), return; end
b = [];
tok = regexp(char(f), '^(absolute|relative|periodic)_(.+)$', 'tokens', 'once');
if ~isempty(tok)                                   % a measure of the PSD analysis, by its band's name
    if isfield(S, 'psd') && isfield(S.psd, 'bands')
        b = S.psd.bands(strcmp(cellfun(@char, {S.psd.bands.name}, 'UniformOutput', false), tok{2}));
    end
elseif ~isempty(regexp(char(f), '^(logpower_.+|mean_power|mean_power_back|mean_power_front|mean_freq)$', 'once')) ...
        && nargin > 2 && ~isempty(band) && isfield(S, 'bands')   % stage 4: the family's band
    b = S.bands(strcmp(cellfun(@char, {S.bands.name}, 'UniformOutput', false), char(band)));
end
if isempty(b), return; end
[lo, hi] = band_edges(b(1), 10, S.iaf);
alpha = min(hi, 12) - max(lo, 8) >= 2;
if f == "mean_freq"
    if alpha, same = iaf_set; end
    return
end
if alpha, same = [same, alpha_set]; end
if hi > 30, same = [same, "hf_temporal"]; end
end

function c = categorical_list(S)
% numeric covariates to code as indicators (S.categorical_covariates)
c = {};
if isfield(S, 'categorical_covariates'), c = cellstr(S.categorical_covariates); end
end

function s = list_or_none(c)
if isempty(c), s = 'none'; else, s = strjoin(c, ', '); end
end

function s = correlation_test(S, partial)
% the StatisticalTest of a correlation: its type and its null distribution
type = S.correlation_type;
s = string(upper(type(1))) + type(2:end) + " r, slope / HC3 SE";
if partial, s = "partial " + s; end
if strcmp(S.correlation_test, 'wild_bootstrap')
    s = s + ", wild bootstrap (Rademacher, null imposed)";
elseif partial
    s = s + ", Smith permutations";               % the score's residuals
else
    s = s + ", permutations";
end
end

function write_both(T, stem)
writetable(T, [stem '.csv']);
try
    writetable(T, [stem '.xlsx']);
catch
end
end

function k = comparison_kind(cmp)
% 'groups', 'paired' (pair_by) or 'change' (pair_by and change): comparison_units
k = 'groups';
if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by)
    k = 'paired';
    if isfield(cmp, 'change') && ~isempty(cmp.change), k = 'change'; end
end
end

function c = comparison_covariates(cmp)
% the covariates of a paired comparison (its own field; none by default)
c = {};
if isfield(cmp, 'covariates') && ~isempty(cmp.covariates), c = cellstr(cmp.covariates); end
end

function test = test_name(S, U, cmp, names, blocks)
% the StatisticalTest column: the statistic, the covariates and the null
if strcmp(U.kind, 'paired')
    n = U.n_units;
    null = "sign flips";
    if n < 31 && 2 ^ n - 1 <= S.n_perm, null = "sign flips (all 2^" + n + " patterns)"; end
    if isempty(names)
        test = "paired t, " + null;
    else
        test = "paired t, covariates (" + strjoin(string(names), ", ") + "), Freedman-Lane " + null + " (approximate)";
    end
    return
end
null = "sign flips";
if strcmp(S.group_test, 'permutation')
    null = "permutations";
    if ~isempty(U.blocks), null = null + " within " + blocks; end
end
if isempty(names) && isempty(U.blocks)
    test = "Welch t, " + null;
elseif isempty(names)
    test = "Welch-type G (variance groups: group x " + blocks + "), " + null;
else
    vg = "";
    if ~isempty(U.blocks), vg = " (variance groups: group x " + blocks + ")"; end
    test = "ANCOVA (" + strjoin(string(names), ", ") + "), Welch-type G" + vg + ", Freedman-Lane " + null;
end
if strcmp(U.kind, 'change')
    test = "change (" + spec_text(cmp.change{1}) + ") - (" + spec_text(cmp.change{2}) + "), " + test;
end
end

function s = spec_text(spec)
% conditions {column, operator, value; ...} as text: 'time == T1 & condition == EC'
p = strings(size(spec, 1), 1);
for i = 1:size(spec, 1)
    v = spec{i, 3};
    if iscell(v), v = "{" + strjoin(string(v), ", ") + "}"; end
    p(i) = string(spec{i, 1}) + " " + string(spec{i, 2}) + " " + string(v);
end
s = strjoin(p, " & ");
end

function repeated_subjects(S, T, in, name)
% a warning when a correlation set holds two recordings of one subject (the
% subject columns named by pair_by in S.comparisons): its tests take the
% recordings as independent subjects
cols = {};
for c = S.comparisons(:)'
    if isfield(c, 'pair_by') && ~isempty(c.pair_by) && ismember(c.pair_by, T.Properties.VariableNames)
        cols{end + 1} = c.pair_by; %#ok<AGROW>
    end
end
cols = unique(cols);                              % (unique of none is 0 x 1: a loop by index)
for i = 1:numel(cols)
    c = cols(i);
    v = strtrim(string(T.(c{1})(in)));
    v = v(~ismissing(v) & v ~= "");
    if numel(unique(v)) < numel(v)
        warning('permu:repeated_subjects', ['Correlation set %s: some subjects (column %s) have several ' ...
            'recordings in the set, which its tests take as independent subjects: select one recording per ' ...
            'subject (e.g. one time and condition) in its subjects'], name, c{1});
    end
end
end

function [vals, ylab] = figure_values(S, T, k, y, gk, param)
% the values drawn for comparison k of one feature and state (y: every
% recording): each group's recordings; for a paired comparison each side's
% recordings of the complete pairs and, third, the pairs [A B] for their
% lines; for a change comparison each group's changes
ylab = param;
cmp = S.comparisons(k);
kind = comparison_kind(cmp);
if strcmp(kind, 'groups')
    vals = {y(gk(1).in), y(gk(2).in)};
    return
end
[~, U] = evalc('comparison_units(T, cmp, '''', S.id_column)');   % its note on unpaired subjects was given
if strcmp(kind, 'paired')
    pr = [y(U.row1), y(U.row0)];
    pr = pr(all(~isnan(pr), 2), :);
    vals = {pr(:, 1), pr(:, 2), pr};
else
    d = y(U.row1) - y(U.row0);
    vals = {d(U.isA), d(~U.isA)};
    ylab = "change in " + param + " (" + spec_text(cmp.change{1}) + " - " + spec_text(cmp.change{2}) + ")";
end
end
