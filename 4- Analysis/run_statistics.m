function failures = run_statistics(S)
%RUN_STATISTICS  The statistics and network figures (the last stage: 4, or 3 without the states).
%   run_statistics() or run(...) uses pipeline_settings(); run_statistics(S)
%   uses the settings S. A variable S in the workspace is not used.
%   failures = run_statistics(...): the steps that failed (string array:
%   what, message; empty when none). A failing family, NBS, reliability or
%   figure does not stop the others: it is named on the console, in
%   failures.csv (Statistical analysis/; none: no file) and in the column
%   status of summary.csv ("failed"), the last lines of the log count them,
%   and the adjustment over families covers only the families that ran.
%   S.stop_on_error = true stops at the first failure instead. Stage 1 outputs
%   made with other settings, code or inputs than now stop it in any case
%   (stage1_outputs), and so does a covariate that is a measure of the
%   spectral profile with S.spectral_profile = false (never made:
%   prepare_spectral_covariates). Each run starts by emptying Statistical analysis/,
%   NBS/ and Network visualization/ of its analysis folder (the cached
%   state contrasts, state_contrasts_*.mat, are kept), so no table, figure
%   or log of an earlier run is left beside the new ones.
% This main script runs, for every band and inverse method of the settings,
% the analyses below; static-only runs (S.dynamic = false, the only mode of
% EEGSourceFC, which has none of the state functions) run only the
% spectral profile, the IAF, the checks before the families and the static
% analyses (Static only, below):
%   five analyses (functions of the same names):
%     permu_ttest_permu_corr_microfeatures_multcomp_BNS  temporal features of the states
%     permu_ttest_permu_corr_GT_multcomp_BNS             graph metrics of the states
%     permu_ttest_permu_corr_language_GT_multcomp_BNS    language networks of the states
%       (each for the raw and the smoothed labels, S.label_sets)
%     static_GT_metrics_stats_permu                      graph metrics of the static matrix
%       (the family 'global' of static_analysis, below)
%     static_language_GT_metrics_stats_permu             language networks of the static matrix
%       (each for the whole-recording and the window-mean matrix, S.static_matrices)
%   the sequence features (permu_ttest_permu_corr_sequencefeatures_BNS,
%     S.sequence_features; each label set): Markov and information features
%     of each recording's state sequence, computed by stage 3
%   the state-free features (state_free_features, S.state_free): how the
%     connectivity of the windows varies without states (variability,
%     autocorrelation, gradient scores of node strength, components)
%   the window measures (window_measures, S.window_measures): band power,
%     frequency, muscle and eye indices of every window, per recording, and
%     how much the states follow them
%   the variability against surrogates (surrogate_variability,
%     S.surrogate_variability): the window-to-window SD and CV of mean
%     connectivity against stationary surrogates with the same spectra
%   each with every group comparison (S.comparisons, covariates
%   S.covariates) and every correlation set (S.correlations,
%   S.covariate_sets);
%   the static analyses (static_analysis): for every measure of
%     S.static_measures and matrix of S.static_matrices, the feature
%     families of S.static_families (global: Strength, ClustCoeff, CPL;
%     networks; regions; power), the network-based statistic with network
%     enrichment and edge tables (compute_NBS_analysis), the split-half
%     reliability (S.reliability) and the group mean matrices;
%   then the network scripts: compute_export_nodes_edges,
%   node_strength_RSN, state_network_contrast (the networks each state
%   strengthens or weakens, tested over recordings with a spin test),
%   plot_state_networks (connectograms and brain views of the states),
%   compute_language_network_strength; the split-half reliability of the
%   recording-level measures (state_reliability, S.reliability); how cut
%   the recordings of the states are, with a warning when the groups differ
%   (state_pieces: durations count whole segments only); and checks
%   of the duration differences by ranks, without outliers and beyond
%   coverage (duration_checks, S.duration_checks; not a test family);
%   with individual bands (S.individual_bands), also the individual alpha
%   frequency itself (group comparisons, correlations; Statistical analysis/IAF);
%   first of all, the spectral profile of every recording
%   (spectral_profile_features, S.spectral_profile: alpha frequency and
%   peak, 1/f background, muscle and eye indices at the scalp), joined to
%   the subject table, so that its measures can be covariates of every
%   family, and tested as the family 'spectral' (Statistical
%   analysis/spectral_profile; a measure that is a covariate is tested
%   adjusted for the other covariates, not for itself);
%   before the families, the number of recordings of every comparison and
%   correlation set against what its test needs, with the covariates each
%   can use (check_sample_sizes: a warning names those that cannot be
%   tested, whose rows would be NaN or absent; the counts of the summary
%   are the tests with a p-value), and, before any test, the number of
%   families at most (planned_families: the feature families of the
%   settings times the comparisons and correlation sets with scores,
%   family_units) with what the number of permutations allows for them
%   (resolution_note; a warning, run_statistics:resolution, when fewer than
%   9 permutations may reach a family's largest statistic for it to be
%   selected alone), so that a run with too few permutations can be
%   stopped before its tests.
% Multiple testing: a family is one feature family x one comparison or
% correlation set, for one band and inverse method. Every test of a family
% runs on the same permutations, so the family's largest statistic can be
% compared with the largest of each permutation (max-statistic, Westfall-
% Young): family_p, the family as a whole, and p_maxT_family, each test's
% step-down max-T p (the strongest test against the largest of each
% permutation, each next one against the largest over the tests not
% stronger; stepdown_maxT). The families of the whole run are selected by Benjamini-
% Hochberg over their family_p, and a test of a selected family is
% significant when p_bb = p_maxT_family x F / R <= alpha (Benjamini-
% Bogomolov: family_q, family_selected, p_bb, significant; family_adjust).
% q_fdr, the Benjamini-Hochberg q within the family (the console
% lines "within-family q < alpha" count these), describes; it does not
% decide. The tables are rewritten with these columns at the end of the
% stage; families.csv lists every family with F and R; the figures of tests
% that are not significant after this adjustment are removed (they are
% drawn for p_maxT_family <= alpha), and the last lines give the number of
% significant tests and the permutation resolution (resolution_note).
% Provenance: the code of the statistics
% (code_fingerprint(S, 'statistics')) and the subject table
% (file_fingerprint) in the log, in summary.csv (code_fingerprint,
% subject_table_fingerprint) and in provenance_stage<n>.mat (n the stage's
% number: 4, or 3 without the states). With one row per subject
% (S.table_id_field) or columns per time point (S.wide_by), the table used,
% one row per recording, in Statistical analysis/subject_table_used.csv, its
% fingerprint (subject_table_used) in the log and the provenance.
% Outputs in results/Connectivity/BNS analysis/<run>/Analysis/; the log,
% the settings and a summary of every family in Statistical analysis/.
% Static only (S.dynamic = false: no windows, no states): the spectral
% profile, the IAF and the static analyses, in results/Statistics/<run>/
% (analysis_dir). With S.analysis_name, a variant of the statistics next
% to them: Analysis_<analysis_name>/ (Statistics/<run>_<analysis_name>/).
% A run again replaces the statistics of the same settings; statistics
% made with other settings stop the run before anything is deleted
% (guard_outputs), unless S.replace_outputs = true. The settings are stored
% when a run starts (provenance_stage<n>.mat, complete = false until it
% ends), so the outputs of a run that stopped early are guarded too (not
% one that stopped before any result: only its settings and log). The states must be
% those of the current settings of the states (stored with them by stage
% 3): else the run stops (run the states again).
% Features only (S.statistical_analysis = false): every family's features
% are computed and written (features_<family>.csv in its folder; the static
% ones in features_<matrix>.csv), with the descriptive outputs (spectral
% profile, state pieces, nodes and edges, network strength, state figures,
% split-half reliability, group mean matrices), and nothing is tested: no
% group comparison or correlation, NBS, duration check, state network
% contrast, sample-size check, permutation-resolution note or adjustment
% over families (no families.csv). summary.csv lists the families with
% status "features only". No test uses S.comparisons, S.correlations,
% S.covariate_sets or S.covariates: the comparisons only shape the group
% mean matrices (their difference panels); the subject table still gives
% the groups.
% Settings from pipeline_settings.m, or the argument S.

stage_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(stage_dir));
if nargin < 1, S = []; end
S = setup_toolboxes(stage_settings(S, 'run_statistics'));
adir = analysis_dir(S);
out = fullfile(adir, 'Statistical analysis');
tests = S.statistical_analysis;                 % false: features only, no test
if tests && ~S.spectral_profile, prepare_spectral_covariates(S); end   % a covariate of the spectral profile, which is off: stops
if S.dynamic, check_states(S); end              % the states tested are those of the current settings
guard_statistics(S, adir);                      % statistics of other settings are kept: the run stops
if ~isempty(S.subs_info) || tests                % a table that stops the run: before anything is deleted
    evalc('check_subject_table(S, false);');     % (its report goes to the log below; no S.subs_info: the table
end                                              % built from the recordings)
clear_outputs(adir);
mkdir(out);
[~, stage_n] = stage_folder(S.root, 'Analysis');   % the number of this stage (4, or 3 without the states)
% the settings from the start (complete = false until the end), so that the
% outputs of a run that stops early are guarded too (guard_statistics)
provenance = struct('stage', stage_n, 'date', char(datetime('now')), 'settings', S, ...
    'snapshot', statistics_snapshot(S), 'complete', false);
save(fullfile(out, sprintf('provenance_stage%d.mat', stage_n)), 'provenance');
diary(fullfile(out, 'analysis_log.txt'));
log_off = onCleanup(@() diary('off'));          % also when the run stops on an error %#ok<NASGU>
stage_name = sprintf('Stage %d', stage_n);
if ~S.dynamic, stage_name = 'Statistics (static only)'; end
table_name = S.subs_info;
if isempty(table_name), table_name = 'none, built from the recordings'' names (S.id_fields)'; end
if tests
    fprintf('%s, %s, %d permutations, seed %d\nSubject table: %s\nCovariates of the group comparisons: %s\n', ...
        stage_name, char(datetime('now')), S.n_perm, S.seed, table_name, strjoin([{''}, S.covariates], ' '));
else
    stage_name = [stage_name ' (features only)'];
    fprintf(['%s, %s, seed %d\nSubject table: %s\nFeatures only (S.statistical_analysis = false): the features ' ...
        'of every family, no tests\n'], stage_name, char(datetime('now')), S.seed, table_name);
end
t_start = tic;
if ~isempty(S.subs_info) || tests                % the table against the recordings (also when run alone)
    check_subject_table(S, false);
end
table_used = subject_table_used(S, out);         % one row per subject or columns per time point: the table used
[~, code] = code_fingerprint(S, 'statistics');      % provenance: the code and the subject table
table_fp = '';
if ~isempty(S.subs_info) && isfile(S.subs_info), table_fp = file_fingerprint({S.subs_info}); end
fprintf('Code of the statistics: %s; subject table: %s\n', code, table_fp);
window_mean_note(S);
do_language = ~isempty(S.language_file) && isfile(S.language_file);
if do_language && strcmpi(S.conn{S.co}, 'dwpli')    % its positive part: noise around 0
    fprintf(['Language networks not tested: their strength, share and laterality use the positive part ' ...
        'of the state measure, and dwPLI is centred on 0 without coupling, so its positive part grows ' ...
        'with the noise\n']);
    do_language = false;
end
try                                             % the families, at most, against the permutations: before the tests
    nF = 0;
    if tests, nF = planned_families(S, do_language); end
    if nF > 0
        [note, e] = resolution_note(S.n_perm, S.alpha, nF, "at most, counted before the tests");
        if e < 9, warning('run_statistics:resolution', '%s', note); else, fprintf('%s\n', note); end
    end
catch err
    fprintf('%s\n', resolution_note(S.n_perm, S.alpha));
    warning('run_statistics:families', 'Families not counted before the tests: %s', err.message);
end
summary = {};
failures = strings(0, 2);                       % what, message (failures.csv)
stop = isfield(S, 'stop_on_error') && S.stop_on_error;
done = struct('tag', {}, 'dir', {}, 'G', {}, 'C', {});   % every family's tables, for the adjustment over families
% the spectral profile (S.spectral_profile): before every other family,
% which can use its measures as covariates (read_subject_table)
P = [];
if S.spectral_profile
    fprintf('\n=== spectral profile ===\n');
    try
        [P, tested] = spectral_profile_features(S);
    catch err
        failures = note_failure(failures, 'spectral profile', err, stop);
        % its table of an earlier run (other settings or recordings) is
        % removed, so that no family joins its measures as covariates or
        % scores (read_subject_table): a covariate that needs them stops
        % its family, naming the file
        old = fullfile(S.results, 'Connectivity', 'spectral_profile.csv');
        if isfile(old)
            delete(old);
            fprintf(2, 'spectral_profile.csv of an earlier run removed: its measures are not used in this run\n');
        end
    end
end
try                                             % with the spectral measures, which can be covariates
    if tests, check_sample_sizes(S); end
catch err
    warning('run_statistics:sample_size', 'Sample sizes not checked: %s', err.message);
end
if ~isempty(P)                                  % a measure that is a covariate: tested adjusted for the
    try                                         % others, not for itself (permu_ttest_permu_corr_BNS)
        if tests, fprintf('\n=== spectral profile: tests ===\n'); else, fprintf('\n=== spectral profile: features ===\n'); end
        F = table(repmat(P.ID, numel(tested), 1), repelem(string(tested(:)), height(P), 1), ...
            zeros(height(P) * numel(tested), 1), reshape(P{:, tested}, [], 1), ...
            'VariableNames', {'id', 'feature', 'state', 'value'});
        F = in_groups(S, F(~isnan(F.value), :), 'spectral profile');
        [G, C] = permu_ttest_permu_corr_BNS(S, F, 'spectral', fullfile(out, 'spectral_profile'), ...
            struct('ids', string(P.ID)));       % the recordings' order, whatever measure is missing
        done(end + 1) = struct('tag', "spectral", 'dir', fullfile(out, 'spectral_profile'), 'G', G, 'C', C);
        nG = 0; nC = 0;
        if height(G), nG = nnz(G.q_fdr < S.alpha); end
        if height(C), nC = nnz(C.q_fdr < S.alpha); end
        summary(end + 1, :) = {"spectral", "spectral", n_tests(G), nG, n_tests(C), nC};
        if tests
            fprintf('%-26s group tests %4d (within-family q < %.2f: %d), correlations %5d (within-family q < %.2f: %d)\n', ...
                'spectral', n_tests(G), S.alpha, nG, n_tests(C), S.alpha, nC);
        end
    catch err
        failures = note_failure(failures, 'spectral profile tests', err, stop);
        summary(end + 1, :) = {"spectral", "spectral", NaN, NaN, NaN, NaN};
    end
end
% the individual alpha frequency (only with individual bands): group
% comparisons and correlations, as a feature without states
iaf_file = fullfile(S.results, 'Connectivity', 'iaf.csv');
if S.iaf_used && isfile(iaf_file)
    o = detectImportOptions(iaf_file, 'FileType', 'text', 'Delimiter', ',');   % run_all writes commas
    o = setvartype(o, intersect({'recording', 'ID', 'IAF_source', 'IAF_flag'}, o.VariableNames), 'string');
    I = readtable(iaf_file, o);
    I = I(~isnan(I.IAF), :);
    F = table(I.ID, repmat("IAF", height(I), 1), zeros(height(I), 1), I.IAF, ...
        'VariableNames', {'id', 'feature', 'state', 'value'});
    F = in_groups(S, F, 'IAF');
    fprintf('\n=== individual alpha frequency (%d recordings) ===\n', height(I));
    try
        [G, C] = permu_ttest_permu_corr_BNS(S, F, 'IAF', fullfile(out, 'IAF'));
        done(end + 1) = struct('tag', "IAF", 'dir', fullfile(out, 'IAF'), 'G', G, 'C', C);
        nG = 0; nC = 0;
        if height(G), nG = nnz(G.q_fdr < S.alpha); end
        if height(C), nC = nnz(C.q_fdr < S.alpha); end
        summary(end + 1, :) = {"IAF", "IAF", n_tests(G), nG, n_tests(C), nC};
        if tests
            fprintf('%-26s group tests %4d (within-family q < %.2f: %d), correlations %5d (within-family q < %.2f: %d)\n', ...
                'IAF', n_tests(G), S.alpha, nG, n_tests(C), S.alpha, nC);
        end
    catch err
        failures = note_failure(failures, 'IAF statistics', err, stop);
        summary(end + 1, :) = {"IAF", "IAF", NaN, NaN, NaN, NaN};
    end
end
checks = containers.Map();                      % the checks of each tag's states (stage 3, state_checks)
for b = 1:numel(S.bands)
    for iv = 1:numel(S.inv)
        band = S.bands(b).name;
        inv = S.inv{iv};
        tag = sprintf('%s_%s_%s', inv, band, S.conn{S.co});
        if S.dynamic, fprintf('\n=== %s ===\n', tag); else, fprintf('\n=== %s %s ===\n', inv, band); end
        runs = cell(0, 2);
        if S.dynamic
            runs = family_runs(S, inv, band, tag, do_language);   % the states and the windows
            try
                checks(tag) = states_checks(S, tag);
            catch err
                failures = note_failure(failures, sprintf('%s: checks of the states', tag), err, stop);
            end
        end
        for k = 1:size(runs, 1)
            t0 = tic;
            fig_err = [];
            try
                if strcmp(runs{k, 1}, 'window_measures')   % its figure's failure apart: not the family's
                    [G, C, fig_err] = runs{k, 2}();
                else
                    [G, C] = runs{k, 2}();
                end
            catch err                              % one family failing does not stop the others
                failures = note_failure(failures, sprintf('%s: %s', tag, runs{k, 1}), err, stop);
                summary(end + 1, :) = {string(tag), string(runs{k, 1}), NaN, NaN, NaN, NaN}; %#ok<AGROW>
                continue
            end
            if ~isempty(fig_err)
                failures = note_failure(failures, sprintf('%s: state region power figure', tag), fig_err, stop);
            end
            done(end + 1) = struct('tag', string(tag), 'dir', fullfile(out, tag), 'G', G, 'C', C); %#ok<AGROW>
            nG = 0; nC = 0; nGt = n_tests(G); nCt = n_tests(C);
            if height(G), nG = nnz(G.q_fdr < S.alpha); end
            if height(C), nC = nnz(C.q_fdr < S.alpha); end
            summary(end + 1, :) = {string(tag), string(runs{k, 1}), nGt, nG, nCt, nC}; %#ok<AGROW>
            if tests
                fprintf('%-26s group tests %4d (within-family q < %.2f: %d), correlations %5d (within-family q < %.2f: %d)  [%.0f s]\n', runs{k, 1}, ...
                    nGt, S.alpha, nG, nCt, S.alpha, nC, toc(t0));
            end
        end
        % the static analyses: features, NBS, reliability, figures of every
        % measure of S.static_measures
        t0 = tic;
        try
            [res, f_static] = static_analysis(S, inv, band, adir);   % its own failures listed, the others kept
            failures = [failures; f_static]; %#ok<AGROW>
        catch err
            failures = note_failure(failures, sprintf('%s %s: static analyses', inv, band), err, stop);
            res = struct('tag', {}, 'family', {}, 'dir', {}, 'G', {}, 'C', {}, 'seconds', {}, 'failed', {});
            summary(end + 1, :) = {string(tag), "static", NaN, NaN, NaN, NaN}; %#ok<AGROW>
        end
        for r = res
            if r.failed
                summary(end + 1, :) = {r.tag, r.family, NaN, NaN, NaN, NaN}; %#ok<AGROW>
                continue
            end
            done(end + 1) = struct('tag', r.tag, 'dir', r.dir, 'G', r.G, 'C', r.C); %#ok<AGROW>
            nG = 0; nC = 0; nGt = n_tests(r.G); nCt = n_tests(r.C);
            if height(r.G), nG = nnz(r.G.q_fdr < S.alpha); end
            if height(r.C), nC = nnz(r.C.q_fdr < S.alpha); end
            summary(end + 1, :) = {r.tag, r.family, nGt, nG, nCt, nC}; %#ok<AGROW>
            if tests
                fprintf('%-26s %-24s group tests %4d (within-family q < %.2f: %d), correlations %5d (within-family q < %.2f: %d)\n', r.tag, r.family, ...
                    nGt, S.alpha, nG, nCt, S.alpha, nC);
            end
        end
        fprintf('static analyses: %.0f s\n', toc(t0));
        if ~S.dynamic, continue; end
        try                                         % how cut the recordings are (durations count whole segments)
            state_pieces(S, tag);
        catch err
            failures = note_failure(failures, sprintf('%s: pieces of the recordings', tag), err, stop);
        end
        if S.duration_checks && tests               % robustness of the duration differences (not a family)
            for ls = S.label_sets
                try
                    duration_checks(S, tag, ls{1});
                catch err
                    failures = note_failure(failures, sprintf('%s: duration checks (%s)', tag, ls{1}), err, stop);
                end
            end
        end
        steps = {@() compute_export_nodes_edges(S, tag), @() node_strength_RSN(S, tag), ...
                 @() state_network_contrast(S, inv, band, tag), @() plot_state_networks(S, tag), ...
                 @() compute_language_network_strength(S, tag)};
        if ~tests, steps(3) = []; end               % the state network contrast: a test
        if S.reliability, steps{end + 1} = @() state_reliability(S, inv, band, tag); end %#ok<AGROW>
        for k = 1:numel(steps)
            try
                steps{k}();
            catch err
                name = func2str(steps{k});
                if contains(name, 'plot_state_networks'), name = 'state network figures'; end   % figures only
                if endsWith(err.identifier, ':figure')   % its tables written, then a figure failed
                    name = [extractBefore(err.identifier, ':') ' figure'];
                end
                failures = note_failure(failures, sprintf('%s: %s', tag, name), err, stop);
            end
        end
    end
end
names = {'tag', 'family', 'group_tests', 'group_q_below_alpha', 'correlations', 'corr_q_below_alpha'};
if isempty(summary)                             % no family (e.g. S.static_families empty, static only)
    summary = table(strings(0, 1), strings(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
        'VariableNames', names);
else
    summary = cell2table(summary, 'VariableNames', names);
end
summary.status = repmat("ok", height(summary), 1);
if tests
    try                                         % the NBS of every analysis: one FDR over the run (exploratory)
        Qn = nbs_run_q(fullfile(adir, 'NBS'), S.alpha);
        if height(Qn), writetable(Qn, fullfile(adir, 'NBS', 'components.csv')); end
    catch err
        failures = note_failure(failures, 'NBS over the run (q_run)', err, stop);
    end
end
summary.status(isnan(summary.group_tests)) = "failed";   % a family that failed: no tests, no adjustment
if tests
    [summary, families] = adjust_over_families(done, summary, S.alpha, S.figures, S.n_perm, S.figures_within_family);
else                                            % features only: the families, without counts of tests
    summary.status(summary.status == "ok") = "features only";
    summary = summary(:, {'tag', 'family', 'status'});
    families = table();
end
[summary, families] = with_states_checks(summary, families, checks);
summary.code_fingerprint = repmat(string(code), height(summary), 1);
summary.subject_table_fingerprint = repmat(string(table_fp), height(summary), 1);
writetable(summary, fullfile(out, 'summary.csv'));
if tests, writetable(families, fullfile(out, 'families.csv')); end
failures_file = fullfile(out, 'failures.csv');
if isempty(failures)
    if isfile(failures_file), delete(failures_file); end   % none from an earlier run
else
    writetable(table(failures(:, 1), failures(:, 2), 'VariableNames', {'what', 'message'}), failures_file);
end
if height(families)
    fprintf(['\n%d families with tests, %d selected (FDR %.2f over families); %d significant tests after the ' ...
        'selection adjustment (group comparisons %d, correlations %d; within-family FDR q <= %.2f, not a decision: %d)\n'], ...
        families.F(1), families.R(1), S.alpha, sum(families.n_significant), sum(summary.group_significant), ...
        sum(summary.corr_significant), S.alpha, sum(families.n_q_fdr));
    [note, e] = resolution_note(S.n_perm, S.alpha, families.F(1));
    if e < 9, warning('run_statistics:resolution', '%s', note); else, fprintf('%s\n', note); end   % < 9: decided by a few permutations
end
provenance = struct('stage', stage_n, 'date', char(datetime('now')), 'settings', S, 'summary', summary, ...
    'families', families, 'code', code, 'subject_table', table_fp, 'subject_table_used', table_used, ...
    'snapshot', statistics_snapshot(S), 'complete', true);
save(fullfile(out, sprintf('provenance_stage%d.mat', stage_n)), 'provenance');
if isempty(failures)
    fprintf('%s finished in %.1f min: %s\n', stage_name, toc(t_start) / 60, fileparts(out));
else
    fprintf(2, ['%s finished in %.1f min WITH %d FAILURE(S) (failures.csv; the adjustment over families ' ...
        'covers only the families that ran):\n'], stage_name, toc(t_start) / 60, size(failures, 1));
    fprintf(2, '  %s: %s\n', failures');
    fprintf('Outputs: %s\n', fileparts(out));
end
diary off
end

function runs = family_runs(S, inv, band, tag, do_language)
% the feature families of the states and the windows of one band and
% inverse (name, function), in the order they run; also counted before the
% tests (planned_families)
runs = cell(0, 2);
lang_files = dir(fullfile(bns_run_dir(S), 'Results', ['language_GT_metrics_*_' tag '.mat']));
for ls = S.label_sets
    runs(end + 1, :) = {['microfeatures_' ls{1}], @() permu_ttest_permu_corr_microfeatures_multcomp_BNS(S, tag, ls{1})}; %#ok<AGROW>
    runs(end + 1, :) = {['GT_' ls{1}], @() permu_ttest_permu_corr_GT_multcomp_BNS(S, tag, ls{1})}; %#ok<AGROW>
    if S.sequence_features                      % Markov and information features of the sequences
        runs(end + 1, :) = {['sequence_' ls{1}], @() permu_ttest_permu_corr_sequencefeatures_BNS(S, tag, ls{1})}; %#ok<AGROW>
    end
    if do_language && ~isempty(lang_files)      % the states made language features for this atlas
        runs(end + 1, :) = {['language_' ls{1}], @() permu_ttest_permu_corr_language_GT_multcomp_BNS(S, tag, ls{1})}; %#ok<AGROW>
    end
end
for st = S.static_matrices
    if do_language && ~isempty(lang_files)
        runs(end + 1, :) = {['static_language_' st{1}], @() static_language_GT_metrics_stats_permu(S, inv, band, st{1})}; %#ok<AGROW>
    end
end
if S.state_free                                 % window-to-window variation without states
    runs(end + 1, :) = {'state_free', @() state_free_features(S, inv, band, tag)};
end
if S.window_measures                            % power, frequency and artefacts of the windows
    runs(end + 1, :) = {'window_measures', @() window_measures(S, inv, band, tag)};
end
if S.surrogate_variability                      % variability beyond what the spectra imply
    runs(end + 1, :) = {'surrogate_variability', @() surrogate_variability(S, inv, band, tag)};
end
end

function nF = planned_families(S, do_language)
% the number of families of the run, at most, before any test: the feature
% families these settings test (the spectral profile, the IAF, those of the
% states and windows of every band and inverse, family_runs, and the
% static ones, planned_static_families) times the comparisons and
% correlation sets with scores (family_units); fewer when a test lacks
% recordings or a family fails. The subject table without the measures
% the pipeline joins to it (not made yet; scores are the table's own)
kinds = double(S.spectral_profile) + double(S.iaf_used && isfile(fullfile(S.results, 'Connectivity', 'iaf.csv')));
for b = 1:numel(S.bands)
    for iv = 1:numel(S.inv)
        tag = sprintf('%s_%s_%s', S.inv{iv}, S.bands(b).name, S.conn{S.co});
        if S.dynamic, kinds = kinds + size(family_runs(S, S.inv{iv}, S.bands(b).name, tag, do_language), 1); end
        for st = 1:numel(S.static_matrices)
            for m = 1:numel(S.static_measures)
                kinds = kinds + numel(planned_static_families(S, st, m));
            end
        end
    end
end
T = [];
if ~isempty(S.subs_info) && isfile(S.subs_info)
    T = read_subject_table(rmfield(S, 'results'));
elseif isempty(S.subs_info)                     % the table built from the recordings (none yet: the comparisons only)
    try, T = read_subject_table(S); catch, end
end
nF = kinds * family_units(S, T);
end

function V = statistics_snapshot(S)
% the settings that shape the statistics (settings_snapshot): all but the
% PSD analysis's own (S.psd), the settings this run does not use
% (unused_settings: those of the states in a static-only run, ...), and
% the settings of stage 3 that shape no output the statistics read (the
% flag of other numbers of states, S.k_alternatives, and the continuum
% test); a change of those does not stop the statistics
V = settings_snapshot(S);
V = rmfield(V, intersect(fieldnames(V), [{'psd', 'k_alternatives', 'continuum_test'}, unused_settings(S)]));
end

function guard_statistics(S, adir)
% the statistics in adir were made with the settings in their provenance
% file (written when a run starts, complete = false, and again when it
% ends): other settings stop the run (guard_outputs) before anything is
% deleted, unless S.replace_outputs; the same settings are run again. A run
% that stopped before any result (e.g. on stage 1 outputs of other
% settings) left only its settings and log: nothing to keep
p = dir(fullfile(adir, 'Statistical analysis', 'provenance_stage*.mat'));
if isempty(p), return; end
w = load(fullfile(p(1).folder, p(1).name), 'provenance');
if isfield(w.provenance, 'snapshot'), old = w.provenance.snapshot; else, old = statistics_snapshot(w.provenance.settings); end
where = adir;
if isfield(w.provenance, 'complete') && ~w.provenance.complete
    x = dir(fullfile(adir, '**', '*'));
    x = x(~[x.isdir] & ~startsWith({x.name}, {'provenance_stage', 'state_contrasts_'}) & ...
        ~ismember({x.name}, {'analysis_log.txt', 'subject_table_used.csv'}));
    if isempty(x), return; end                     % (the cached state contrasts are kept anyway)
    where = sprintf('%s (statistics of a run that did not finish)', adir);
end
guard_outputs(S, where, old, statistics_snapshot(S), ['Set S.analysis_name to write the new statistics ' ...
    'next to them (Analysis_<analysis_name>, or Statistics/<run>_<analysis_name> without states).']);
end

function check_states(S)
% the states of every band and inverse were made with the current settings
% of the states, from recordings that the current subject table and ID
% settings give the same IDs and groups, and from the stage 1 outputs there
% now (check_state_outputs); else they are not the states these settings
% describe, and the run stops
run = bns_run_dir(S);
if isfile(fullfile(run, 'provenance_stage3.mat'))
    prov = getfield(load(fullfile(run, 'provenance_stage3.mat'), 'provenance'), 'provenance');
    if isfield(prov, 'complete') && ~prov.complete    % written when stage 3 starts, complete at its end
        warning('run_statistics:states_unfinished', ['The states in %s are those of a run of stage 3 that did ' ...
            'not finish: the bands and inverses it did not reach have no states, or those of the run before it'], run);
    end
end
for b = 1:numel(S.bands)
    for iv = 1:numel(S.inv)
        check_state_outputs(S, sprintf('%s_%s_%s', S.inv{iv}, S.bands(b).name, S.conn{S.co}));
    end
end
end

function clear_outputs(adir)
% the outputs of an earlier run of the statistics in this analysis folder:
% removed, except the cached state contrasts (state_network_contrast)
for d = {'Statistical analysis', 'NBS'}
    if isfolder(fullfile(adir, d{1})), rmdir(fullfile(adir, d{1}), 's'); end
end
nv = fullfile(adir, 'Network visualization');
if ~isfolder(nv), return; end
x = dir(fullfile(nv, '**', '*'));
x = x(~[x.isdir] & ~startsWith({x.name}, 'state_contrasts_'));
for k = 1:numel(x), delete(fullfile(x(k).folder, x(k).name)); end
end

function window_mean_note(S)
% the window mean of a phase measure (S.static_matrices with 'window_mean';
% the default is the whole recording): one warning per run, which the log
% (diary) keeps
phase = intersect(cellstr(S.static_measures), {'wpli', 'ciplv', 'plv', 'pli', 'plv_symorth'}, 'stable');
if isempty(phase) || ~any(strcmp(cellstr(S.static_matrices), 'window_mean')), return; end
if isempty(S.window_length)
    w = sprintf('%g cycles of the band centre: %.2g s in alpha 7-13 Hz', S.window_cycles, S.window_cycles / 10);
else
    w = sprintf('%g s', S.window_length);
end
if isstruct(S.measure_windows) && ~isempty(fieldnames(S.measure_windows)), w = [w '; or S.measure_windows']; end
warning('run_statistics:window_mean', ['Static analyses of the window mean of %s (S.static_matrices with ' ...
    '''window_mean''): the mean of short windows (%s) is biased upwards, the more so the ' ...
    'shorter the window and the narrower the band, and follows band power more than the whole-recording ' ...
    'value; a weak coupling can be missed. For wPLI, the window mean correlated 0.25-0.55 across recordings ' ...
    'with the whole-recording value in one dataset and was 3-8 times it in another. For phase measures ' ...
    'the whole recording (''full'', the default) is recommended; with the window mean, add band power ' ...
    '(the PSD analysis, stage 2) as a covariate. docs/static_mode.md'], strjoin(phase, ', '), w);
% bands anchored on the IAF whose width changes with it (one fixed edge):
% their windows are those of the band at IAF 10 Hz, but window length x
% bandwidth, and so the bias, still follows the IAF (cycles_centre)
vary = {};
for b = 1:numel(S.bands)
    [l8, h8, anchored] = band_edges(S.bands(b), 8, S.iaf);
    if ~anchored, continue; end
    [l12, h12] = band_edges(S.bands(b), 12, S.iaf);
    if abs((h8 - l8) - (h12 - l12)) > 1e-6, vary{end + 1} = S.bands(b).name; end %#ok<AGROW>
end
if ~isempty(vary)
    warning('run_statistics:window_mean_iaf', ['Window mean of %s in band(s) %s, anchored on the IAF with a ' ...
        'width that changes with it (one fixed edge): the windows are the same in every recording, but window ' ...
        'length x bandwidth, and so the window mean''s bias, still follows the IAF (in delta 1 Hz to IAF - 6, ' ...
        'higher at a lower IAF). For these bands use the whole-recording matrices (''full'') or fixed bands. ' ...
        'docs/individual_alpha_frequency.md'], strjoin(phase, ', '), strjoin(vary, ', '));
end
end

function t = states_checks(S, tag)
% the checks of the states of tag (stage 3: results.checks; states made
% before them: computed here from the same results), as a text for the
% tables: "passed", "failed: <checks>", or "" without states; a warning
% when some failed, since their families are tested and adjusted anyway
% (features only, S.statistical_analysis = false: their features written)
t = "";
f = fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']);
if ~isfile(f), return; end
r = getfield(load(f, 'results'), 'results');
if isfield(r, 'checks')
    C = r.checks;
else
    rule = S.k_selection;
    if ~isempty(S.k_fixed), rule = 'S.k_fixed'; end
    ws = warning('off', 'all');                      % (stage 3's warnings: in its log)
    c = onCleanup(@() warning(ws));
    C = state_checks(S, r, S.NCs, rule, tag);
    clear c
end
if C.failed == ""
    t = "passed";
    return
end
t = "failed: " + C.failed;
if S.statistical_analysis
    what = ['are tested and adjusted anyway: read them with the column states_checks of summary.csv and ' ...
        'families.csv'];
else                                            % features only: no tests, no families.csv
    what = 'have their features written anyway: read them with the column states_checks of summary.csv';
end
warning('run_statistics:states_checks', ['%s: checks of the states failed (%s; stage 3, states_checks_%s.csv). ' ...
    'The families of the states (microfeatures, GT, sequence, language) %s'], tag, C.failed, tag, what);
end

function [summary, families] = with_states_checks(summary, families, checks)
% the column states_checks: the checks of the states (states_checks) on the
% rows of their families, "" on the others (state-free, windows, static);
% not added when no family is a state family and no states were checked
% (a static-only run: the column would always be empty)
state_family = @(f) ~cellfun(@isempty, regexp(cellstr(f), '^(microfeatures|GT|sequence|language)_', 'once'));
if checks.Count == 0 && (~height(summary) || ~any(state_family(summary.family))), return; end
summary.states_checks = strings(height(summary), 1);
for i = find(state_family(summary.family))'
    if isKey(checks, char(summary.tag(i))), summary.states_checks(i) = checks(char(summary.tag(i))); end
end
if ~height(families), return; end
families.states_checks = strings(height(families), 1);
key = string(families.family);                     % tag | family | comparison or correlation set
tags = extractBefore(key, " | ");
fam = extractBefore(extractAfter(key, " | "), " | ");
for i = find(~ismissing(fam) & state_family(fillmissing(fam, 'constant', "")))'
    if isKey(checks, char(tags(i))), families.states_checks(i) = checks(char(tags(i))); end
end
end

function failures = note_failure(failures, what, err, stop)
% a step that failed: named on the console and in failures.csv; with
% S.stop_on_error the error stops the stage, and stage 1 outputs made with
% other settings, code or inputs (stage1_outputs) always do
fprintf(2, '%s failed: %s\n', what, err.message);
if stop || ismember(err.identifier, {'stage1_outputs:settings', 'stage1_outputs:input', 'stage1_outputs:conn'})
    diary off
    rethrow(err);
end
failures(end + 1, :) = [string(what), string(err.message)];
end

function [summary, families] = adjust_over_families(done, summary, alpha, figures, n_perm, within)
% Benjamini-Bogomolov over all families of the run (family_adjust); every
% table rewritten with the new columns; the summary gets the number of
% significant tests of each feature family; the figures of the tests that
% are not significant after the adjustment (drawn for p_maxT_family <=
% alpha) are moved to figures/within_family, with its README.txt (within,
% S.figures_within_family: significant within their family only), or
% removed
tabs = {};  fam = {};  where = zeros(0, 3);
for d = 1:numel(done)
    for kind = 1:2
        if kind == 1, T = done(d).G; else, T = done(d).C; end
        if isempty(T) || height(T) == 0, continue; end
        if kind == 1, unit = T.Comparison; else, unit = T.CorrelationSet + " (correlations)"; end
        tabs{end + 1} = T; %#ok<AGROW>
        fam{end + 1} = done(d).tag + " | " + T.Family + " | " + unit; %#ok<AGROW>
        where(end + 1, :) = [d, kind, 0]; %#ok<AGROW>
    end
end
summary.group_significant = zeros(height(summary), 1);
summary.corr_significant = zeros(height(summary), 1);
if isempty(tabs)
    families = table();
    return
end
[tabs, families] = family_adjust(tabs, fam, alpha, n_perm);
kept = 0;  removed = 0;  moved = 0;
for i = 1:numel(tabs)
    d = done(where(i, 1));
    T = tabs{i};
    if where(i, 2) == 1, suffix = '_group_comparison'; col = 'group_significant'; else, suffix = '_correlations'; col = 'corr_significant'; end
    write_both(T, fullfile(d.dir, [char(T.Family(1)) suffix]));
    row = summary.tag == d.tag & summary.family == T.Family(1);
    summary.(col)(row) = nnz(T.significant);
    if figures                                     % the figures drawn for p_maxT_family <= alpha: the significant kept
        [k, r, m] = prune_family_figures(T, d.dir, alpha, within);
        kept = kept + k;  removed = removed + r;  moved = moved + m;
    end
end
if figures                                         % each folder's within_family: its README.txt, or none
    kind = '';                                     % when it holds no figure (none left from an earlier run)
    if within, kind = 'statistics'; end
    for dd = reshape(unique(string({done.dir})), 1, [])
        within_family_note(fullfile(dd, 'figures', 'within_family'), kind, alpha, families);
    end
end
if figures && within && kept + moved > 0
    fprintf(['Figures: %d of the tests significant after the adjustment over families kept, %d moved to ' ...
        'figures/within_family (significant within their family only: exploratory)\n'], kept, moved);
elseif figures && kept + removed > 0
    fprintf(['Figures: %d of the tests significant after the adjustment over families kept, %d removed ' ...
        '(family-wise p <= %.2f only)\n'], kept, removed, alpha);
end
end

function write_both(T, stem)
writetable(T, [stem '.csv']);
try
    writetable(T, [stem '.xlsx']);
catch
end
end

function F = in_groups(S, F, what)
% the recordings in a group of S.groups, as in the other families
% (stage1_outputs, get_subject_groups): by the subject table's column
% S.group_column (a recording without a row is in none), or by the start
% of the ID without one (prefix_groups); the others are left out with a
% warning
from_fields = isfield(S, 'id_fields') && ~isempty(S.id_fields) && ~isempty(S.group_column) && ...
    contains(S.id_fields, ['(?<' S.group_column '>']);   % the group from the file names (get_subject_groups)
if ~isempty(S.group_column) && (~isempty(S.subs_info) || from_fields)
    T = read_subject_table(S);
    [ok, row] = ismember(string(F.id), string(T.(S.id_column)));
    g = strings(height(F), 1);
    g(ok) = string(T.(S.group_column)(row(ok)));
    keep = ok & ismember(lower(strtrim(g)), lower(strtrim(string(S.groups))));
else
    keep = prefix_groups(F.id, S.groups) > 0;
end
if any(~keep)
    warning('run_statistics:no_group', '%s: %s left out (no row in the subject table, or in none of S.groups)', ...
        what, strjoin(unique(string(F.id(~keep))), ', '));
end
F = F(keep, :);
end

function n = n_tests(X)
% tests of a family's table that have a p-value (a test its subjects could
% not support is a row of NaN, never a p-value: perm_ancova_maxT)
n = height(X);
if n && ismember('p_unc', X.Properties.VariableNames), n = nnz(~isnan(X.p_unc)); end
end
