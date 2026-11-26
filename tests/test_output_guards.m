function tests = test_output_guards
%TEST_OUTPUT_GUARDS Outputs made with other settings are kept; settings checked again are derived again.
%   From the pipeline folder:  results = runtests('tests/test_output_guards.m')
%   settings_changes, settings_snapshot and guard_outputs; the folders of
%   S.analysis_name; the statistics stop before replacing statistics made
%   with other settings, or with a covariate that is never made
%   (run_statistics); settings left out with their
%   default value; the outputs of a run that stopped early (stages 3 and
%   4: their settings stored when they start) are guarded too, not those
%   of a run that stopped before any result, and stage 4 warns about
%   states of such a run; stage 1's stored settings hold no code; a head folder
%   by the files stage 1 reads; check_settings run again on checked
%   settings with other measures, bands, groups or S.dynamic derives their
%   values again (S.derived); recordings lost unequally between groups
%   give a warning, and their counts per group (group_counts); the figures
%   of tests significant within their family only moved to
%   figures/within_family or removed (prune_family_figures,
%   within_family_note). Needs no recording.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.root = root;
tc.TestData.tmp = tempname;
mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
if isfolder(tc.TestData.tmp), rmdir(tc.TestData.tmp, 's'); end
end

function test_settings_changes(tc)
A = struct('conn', {{'plv', 'wpli'}}, 'n_perm', 1000, 'iaf', struct('no_peak', 'exclude', 'channels', {{'O1'}}), ...
    'name', 'x', 'none', []);
verifyEmpty(tc, settings_changes(A, A));
B = A;
B.name = "x";  B.none = {};                        % a string and a char, two empty values: the same
B.iaf.channels = 'O1';                             % one name, as a char or in a cell: the same
verifyEmpty(tc, settings_changes(A, B));
B.conn = {'plv', 'aec_orth'};  B.iaf.no_peak = 'nearest';  B.added = 1;   % a field of one only: not counted
verifyEqual(tc, sort(settings_changes(A, B)), sort({'conn', 'iaf.no_peak'}));
B = A;  B.n_perm = NaN;  A.n_perm = NaN;
verifyEmpty(tc, settings_changes(A, B));           % NaN equals NaN
end

function test_settings_left_out_with_their_default(tc)
% settings that the key and the states leave out when they have their
% default value: a change from or to the default counts; S.measure_windows
% is compared as a whole; S.group_test, absent from outputs made before it,
% is 'permutation' there, and S.statistical_analysis true
A = struct('conn', {{'wpli'}});
B = A;  B.scout_function = 'pca';
verifyEqual(tc, settings_changes(A, B), {'scout_function'});
verifyEqual(tc, settings_changes(B, A), {'scout_function'});
B.scout_function = 'mean';
verifyEmpty(tc, settings_changes(A, B));
B = A;  B.k_fixed = 4;
verifyEqual(tc, settings_changes(A, B), {'k_fixed'});
B = A;  B.sequence_windows = 'shortest';
verifyEmpty(tc, settings_changes(A, B));
B = A;  B.measure_windows = struct('wpli', struct('window_length', 2));
verifyEqual(tc, settings_changes(A, B), {'measure_windows'});
A.measure_windows = struct();
verifyEqual(tc, settings_changes(A, B), {'measure_windows'});
C = B;  C.measure_windows = struct('aec_orth', struct('window_length', 2));
verifyEqual(tc, settings_changes(B, C), {'measure_windows'});
C.measure_windows = struct('wpli', struct('window_length', 2));
verifyEmpty(tc, settings_changes(B, C));
B = A;  B.group_test = 'permutation';               % outputs made before S.group_test: permutations
verifyEmpty(tc, settings_changes(A, B));
B.group_test = 'sign_flip';
verifyEqual(tc, settings_changes(A, B), {'group_test'});
B = A;  B.statistical_analysis = true;              % outputs made before S.statistical_analysis: tested
verifyEmpty(tc, settings_changes(A, B));
B.statistical_analysis = false;                     % features only, over statistics with tests: other settings
verifyEqual(tc, settings_changes(A, B), {'statistical_analysis'});
verifyEqual(tc, settings_changes(B, A), {'statistical_analysis'});
end

function test_stage1_settings_without_code(tc)
% the settings stored with stage 1's outputs hold no code or toolbox
% files: a new FieldTrip changes the key (recomputed) but no setting
S = static_test_settings();
S.conn = {'wpli', 'dwpli'};
S.min_segment = 6;
S = check_settings(S);
S.versions.fingerprints.fieldtrip_dwpli = 'one';
[k1, ~, ~, V1] = settings_key(S, '', 'eloreta', 'alpha');
S.versions.fingerprints.fieldtrip_dwpli = 'two';
[k2, ~, ~, V2] = settings_key(S, '', 'eloreta', 'alpha');
verifyNotEqual(tc, k1, k2);
verifyEmpty(tc, settings_changes(V1, V2));
verifyFalse(tc, isfield(V1.dwpli, 'fieldtrip_files'));
verifyEqual(tc, V1.dwpli.epoch_cycles, 6);
S.scout_function = 'pca';                          % left out of the key by default
[~, ~, ~, V3] = settings_key(S, '', 'eloreta', 'alpha');
verifyEqual(tc, settings_changes(V1, V3), {'scout_function'});
end

function test_snapshot_of_a_head_folder(tc)
% a head folder by the files stage 1 reads: the leadfields stage 1 leaves
% there and other files change nothing, an edited surface does; the
% individual bands only when used
d = fullfile(tc.TestData.tmp, 'head');
mkdir(d);
for f = ["tess_head", "tess_outerskull", "tess_innerskull", "tess_cortex", "channel_ASA_10-05_343"]
    x = char(f); save(fullfile(d, f + ".mat"), 'x');
end
S = struct('anatomy', d, 'montages', {{'ASA_10-05_343'}}, 'individual_bands', false, ...
    'bands_individual', struct('name', 'alpha_iaf', 'fmin', 'iaf-bins', 'fmax', 'iaf+bins'));
V1 = settings_snapshot(S);
verifyFalse(tc, isfield(V1, 'bands_individual'));
y = 1; save(fullfile(d, 'ftLeadfield_ASA_10-05_343_normal.mat'), 'y');
writelines("x", fullfile(d, '.DS_Store'));
save(fullfile(d, 'channel_other_cap.mat'), 'y');
verifyEmpty(tc, settings_changes(V1, settings_snapshot(S)));
x = 'edited'; save(fullfile(d, 'tess_cortex.mat'), 'x');
verifyEqual(tc, settings_changes(V1, settings_snapshot(S)), {'anatomy'});
end

function test_snapshot_compares_file_contents(tc)
% a subject table moved to another folder is the same setting; edited, it
% is not; the folders, the run's names and S.replace_outputs are no settings
d = tc.TestData.tmp;
f1 = fullfile(d, 'a', 'table.csv');  f2 = fullfile(d, 'b', 'table.csv');
mkdir(fileparts(f1));  mkdir(fileparts(f2));
writelines(["ID,age"; "s1,30"], f1);  copyfile(f1, f2);
S = struct('subs_info', f1, 'results', 'x', 'run_name', 'r1', 'replace_outputs', false, 'n_perm', 10, ...
    'montages', {{'ASA_10-05_343'}});
T = S;  T.subs_info = f2;  T.results = 'y';  T.run_name = 'r2';  T.replace_outputs = true;
T.figures_within_family = false;                   % the figures only
verifyEmpty(tc, settings_changes(settings_snapshot(S), settings_snapshot(T)));
writelines(["ID,age"; "s1,31"], f2);
verifyEqual(tc, settings_changes(settings_snapshot(S), settings_snapshot(T)), {'subs_info'});
end

function test_guard_outputs(tc)
old = struct('n_perm', 1000, 'covariates', {{'age'}});
new = old;
S = struct('replace_outputs', false);
guard_outputs(S, 'here', old, new, 'Advice.');     % the same settings: nothing
new.covariates = {'age', 'sex'};
verifyError(tc, @() guard_outputs(S, 'here', old, new, 'Advice.'), 'guard_outputs:other_settings');
try
    guard_outputs(S, 'here', old, new, 'Advice.');
catch err
    verifySubstring(tc, err.message, 'covariates');                % names what differs
    verifySubstring(tc, err.message, 'Advice.');
    verifySubstring(tc, err.message, 'S.replace_outputs = true');
end
S.replace_outputs = true; %#ok<STRNU> (used by evalc)
txt = evalc('guard_outputs(S, ''here'', old, new, ''Advice.'');');
verifySubstring(tc, txt, 'replaced');
end

function test_analysis_name_folders(tc)
S = struct('results', tc.TestData.tmp, 'dynamic', false, 'run_name', '', 'analysis_name', '');
verifyEqual(tc, analysis_dir(S), fullfile(tc.TestData.tmp, 'Statistics', 'main'));
verifyEqual(tc, psd_dir(S), fullfile(tc.TestData.tmp, 'PSD', 'main'));
S.analysis_name = 'sex';
verifyEqual(tc, analysis_dir(S), fullfile(tc.TestData.tmp, 'Statistics', 'main_sex'));
verifyEqual(tc, psd_dir(S), fullfile(tc.TestData.tmp, 'PSD', 'main_sex'));
S.run_name = 'r1';
verifyEqual(tc, analysis_dir(S), fullfile(tc.TestData.tmp, 'Statistics', 'r1_sex'));
S = static_test_settings();
S.analysis_name = 'a b';                           % not a folder name
verifyError(tc, @() check_settings(S), 'check_settings:analysis_name');
S.analysis_name = '';  S.replace_outputs = 'yes';
verifyError(tc, @() check_settings(S), 'check_settings:replace_outputs');
S.replace_outputs = false;
S2 = check_settings(S);
verifyTrue(tc, S2.figures_within_family);          % on by default
S.figures_within_family = 0;
S2 = check_settings(S);
verifyEqual(tc, S2.figures_within_family, false);
S.figures_within_family = 'no';
verifyError(tc, @() check_settings(S), 'check_settings:figures_within_family');
end

function test_figures_within_family_moved_or_removed(tc)
% prune_family_figures: of the figures drawn for p_maxT_family <= alpha,
% those of the significant tests stay; the others are moved to
% figures/within_family (S.figures_within_family) or deleted;
% within_family_note writes the folder's README.txt (the rule, F and
% alpha x F) and removes the folder when it has no figure left
addpath(fullfile(stage_folder(tc.TestData.root, 'Analysis'), 'fun'));
T = table(repmat("fam", 4, 1), repmat("A - B", 4, 1), ["x1"; "x2"; "x3"; "x4"], ones(4, 1), ...
    [0.01; 0.03; 0.2; 0.04], [true; false; false; false], ...
    'VariableNames', {'Family', 'Comparison', 'Parameter', 'state', 'p_maxT_family', 'significant'});
for within = [true, false]
    out = fullfile(tc.TestData.tmp, sprintf('within_%d', within));
    mkdir(fullfile(out, 'figures'));
    for r = [1 2 4]                                % drawn: p_maxT_family <= alpha
        writelines("png", fullfile(out, 'figures', family_figure_name(T, r)));
    end
    [k, rm, mv] = prune_family_figures(T, out, 0.05, within);
    left = dir(fullfile(out, 'figures', '*.png'));
    verifyEqual(tc, {left.name}, {family_figure_name(T, 1)});
    wf = fullfile(out, 'figures', 'within_family');
    if within
        verifyEqual(tc, [k, rm, mv], [1, 0, 2]);
        moved = dir(fullfile(wf, '*.png'));
        verifyEqual(tc, sort({moved.name}), sort({family_figure_name(T, 2), family_figure_name(T, 4)}));
        within_family_note(wf, 'statistics', 0.05, table(66, 'VariableNames', {'F'}));
        txt = regexprep(fileread(fullfile(wf, 'README.txt')), '\s+', ' ');
        verifySubstring(tc, txt, 'p_maxT_family) is at most 0.05');
        verifySubstring(tc, txt, 'F = 66 families');
        verifySubstring(tc, txt, 'alpha x F = 3.3');
        delete(fullfile(wf, '*.png'));
        within_family_note(wf, 'statistics', 0.05, table(66, 'VariableNames', {'F'}));
    else
        verifyEqual(tc, [k, rm, mv], [1, 2, 0]);
    end
    verifyFalse(tc, isfolder(wf));                % no figure in it: no folder
end
end

function test_statistics_of_other_settings_kept(tc)
% statistics in the folder, made with other settings: run_statistics stops
% before deleting anything, and names the settings that differ
S = static_test_settings();
S.results = fullfile(tc.TestData.tmp, 'stats');
S = setup_toolboxes(S);
out = fullfile(analysis_dir(S), 'Statistical analysis');
mkdir(out);
provenance = struct('settings', S, 'snapshot', settings_snapshot(rmfield(S, 'psd')));
save(fullfile(out, 'provenance_stage2.mat'), 'provenance');
writelines("kept", fullfile(out, 'summary.csv'));
S2 = S;
S2.n_perm = S.n_perm * 2;
try
    evalc('run_statistics(S2);');
    verifyFail(tc, 'run_statistics ran over statistics of other settings');
catch err
    verifyEqual(tc, err.identifier, 'guard_outputs:other_settings');
    verifySubstring(tc, err.message, 'n_perm');
    verifySubstring(tc, err.message, 'S.analysis_name');
end
verifyEqual(tc, readlines(fullfile(out, 'summary.csv'), 'EmptyLineRule', 'skip'), "kept");
end

function test_statistics_of_an_unfinished_run_kept(tc)
% a run of the statistics stores its settings when it starts (complete =
% false): the outputs of a run that stopped early, with other settings,
% stop the next run too, which says the run did not finish; a run that
% stopped before any result (only its settings and log) does not
S = static_test_settings();
S.results = fullfile(tc.TestData.tmp, 'stats_unfinished');
S = setup_toolboxes(S);
out = fullfile(analysis_dir(S), 'Statistical analysis');
mkdir(out);
provenance = struct('stage', 3, 'settings', S, 'snapshot', settings_snapshot(rmfield(S, 'psd')), 'complete', false);
save(fullfile(out, 'provenance_stage3.mat'), 'provenance');
writelines("partial", fullfile(out, 'analysis_log.txt'));
S2 = S;
S2.n_perm = S.n_perm * 2;
try                                                % only the settings and the log: not stopped by the guard
    evalc('run_statistics(S2);');
catch err
    verifyNotEqual(tc, err.identifier, 'guard_outputs:other_settings', err.message);
end
if isfolder(out), rmdir(out, 's'); end
mkdir(fullfile(out, 'global'));                    % a result of the run that stopped
save(fullfile(out, 'provenance_stage3.mat'), 'provenance');
writelines("partial", fullfile(out, 'analysis_log.txt'));
writelines("partial", fullfile(out, 'global', 'global_group_comparison.csv'));
try
    evalc('run_statistics(S2);');
    verifyFail(tc, 'run_statistics ran over the outputs of an unfinished run of other settings');
catch err
    verifyEqual(tc, err.identifier, 'guard_outputs:other_settings');
    verifySubstring(tc, err.message, 'did not finish');
    verifySubstring(tc, err.message, 'n_perm');
end
verifyEqual(tc, readlines(fullfile(out, 'analysis_log.txt'), 'EmptyLineRule', 'skip'), "partial");
end

function test_states_of_an_unfinished_run_kept(tc)
% stage 3 with a S.run_name stores the settings of the states when it
% starts: a run of other state settings stops before deleting anything,
% also over the outputs of a run that did not finish; stage 4 warns when
% the states are those of an unfinished run of stage 3
if isempty(stage_folder(tc.TestData.root, 'Dynamic connectivity')), return, end   % no states in this pipeline
S = static_test_settings();
S.dynamic = true;  S.save_scouts = true;  S.static_measures = {};  S.static_matrices = {};
S.results = fullfile(tc.TestData.tmp, 'states_unfinished');
S.run_name = 'named';
S = setup_toolboxes(S);
run = bns_run_dir(S);
mkdir(fullfile(run, 'Results'));
provenance = struct('stage', 3, 'settings', S, 'states', states_settings(S), ...
    'tags', struct('tag', {}, 'subjects', {}, 'ids', {}, 'groups', {}), 'complete', false);
save(fullfile(run, 'provenance_stage3.mat'), 'provenance');
S2 = S;
S2.seed = S.seed + 1;
try                                                % no band's states finished: not stopped by the guard
    evalc('compute_modkmeans_states_meta_crit(S2);');
catch err
    verifyNotEqual(tc, err.identifier, 'guard_outputs:other_settings', err.message);
end
provenance.tags = struct('tag', {'eloreta_alpha_wpli'}, 'subjects', {{'a'}}, 'ids', {{'a'}}, 'groups', {{'g'}});
save(fullfile(run, 'provenance_stage3.mat'), 'provenance');   % the states of one band finished
writelines("partial", fullfile(run, 'stage3_log.txt'));
try
    evalc('compute_modkmeans_states_meta_crit(S2);');
    verifyFail(tc, 'stage 3 ran over the states of an unfinished run of other settings');
catch err
    verifyEqual(tc, err.identifier, 'guard_outputs:other_settings');
    verifySubstring(tc, err.message, 'did not finish');
    verifySubstring(tc, err.message, 'seed');
end
verifyEqual(tc, readlines(fullfile(run, 'stage3_log.txt'), 'EmptyLineRule', 'skip'), "partial");
% stage 4 on these states: a warning that they are those of an unfinished
% run (here it then stops on statistics of other settings, before any test)
out4 = fullfile(analysis_dir(S), 'Statistical analysis');
mkdir(out4);
S4 = S;
S4.n_perm = S.n_perm * 2;
provenance = struct('stage', 4, 'settings', S4, 'snapshot', settings_snapshot(rmfield(S4, 'psd')), 'complete', true);
save(fullfile(out4, 'provenance_stage4.mat'), 'provenance');
verifyWarning(tc, @() statistics_until_they_stop(S), 'run_statistics:states_unfinished');
end

function statistics_until_they_stop(S) %#ok<INUSD> (used by evalc)
% run_statistics, which stops at its guard of the statistics (after its
% check of the states)
try
    evalc('run_statistics(S);');
catch err
    if ~strcmp(err.identifier, 'guard_outputs:other_settings'), rethrow(err); end
end
end

function test_statistics_stop_on_a_covariate_never_made(tc)
% a covariate that is a measure of the spectral profile, with
% S.spectral_profile = false: run_statistics stops before any family runs,
% and before deleting anything
S = static_test_settings();
S.results = fullfile(tc.TestData.tmp, 'never_made');
S.subs_info = fullfile(tc.TestData.tmp, 'never_made.csv');
writetable(table(["P01"; "C01"], ["patient"; "control"], [30; 31], 'VariableNames', {S.id_column, S.group_column, 'age'}), S.subs_info);
S.covariates = {'age', 'IAF_cov'};
S = setup_toolboxes(S);
out = fullfile(analysis_dir(S), 'Statistical analysis');
mkdir(out);
writelines("kept", fullfile(out, 'summary.csv'));
try
    evalc('run_statistics(S);');
    verifyFail(tc, 'run_statistics ran with a covariate that is never made');
catch err
    verifyEqual(tc, err.identifier, 'prepare_spectral_covariates:off');
    verifySubstring(tc, err.message, 'IAF_cov');
end
verifyEqual(tc, readlines(fullfile(out, 'summary.csv'), 'EmptyLineRule', 'skip'), "kept");
end

function test_checked_settings_checked_again(tc)
% check_settings on settings already checked, with other measures: the
% values it derived (S.derived) are derived again; values edited since are
% kept; checking twice gives the same settings
S = static_test_settings();                        % static: S.static_measures from S.conn
S = check_settings(S);
verifyEqual(tc, S.static_measures, {'wpli', 'aec_orth'});
verifyEqual(tc, check_settings(S), S);              % checked twice: the same
S.conn = {'plv'};
S2 = check_settings(S);
verifyEqual(tc, S2.static_measures, {'plv'});
verifyEqual(tc, S2.state_conn, 'plv');
S.static_measures = {'plv'};                        % edited since: kept
S.conn = {'plv', 'wpli'};
verifyEqual(tc, check_settings(S).static_measures, {'plv'});
if isempty(stage_folder(tc.TestData.root, 'Dynamic connectivity')), return, end   % no states in this pipeline
D = static_test_settings();
D.dynamic = true;  D.save_scouts = true;
D.conn = {'wpli', 'dwpli'};  D.state_conn = 'dwpli';
D = check_settings(D);
verifyEqual(tc, D.label_sets, {'raw'});            % dwPLI's windows are not smoothed by default
D.state_conn = 'wpli';
D = check_settings(D);
verifyEqual(tc, D.label_sets, {'raw', 'smoothed'});
verifyEqual(tc, D.static_measures, {'wpli'});
D = rmfield(static_test_settings(), {'filter_transition', 'min_segment', 'static_families'});
D.dynamic = true;  D.save_scouts = true;           % the defaults of a run with states, filled in
D = check_settings(D);
verifyEqual(tc, {D.filter_transition, D.min_segment}, {'window', 4});
D.dynamic = false;                                 % then static only: the static-only defaults
evalc('D = check_settings(D);');
verifyEqual(tc, {D.filter_transition, D.min_segment}, {'brainstorm', 6});
end

function test_checked_again_bands_and_groups(tc)
% the individual bands and the group file names, derived by check_settings,
% are derived again when their settings change
S = static_test_settings();
B = S.bands;
S.individual_bands = true;
S.bands_individual = struct('name', 'alpha_iaf', 'fmin', 'iaf-bins', 'fmax', 'iaf+bins');
S = check_settings(S);
verifyEqual(tc, {S.bands.name}, {'alpha_iaf'});
S.individual_bands = false;
S = check_settings(S);
verifyEqual(tc, S.bands, B);
S.groups = {'a', 'b', 'c'};
S = check_settings(S);
verifyEqual(tc, S.group_files, {'a', 'b', 'c'});
S.groups = {'a', 'b'};
S = check_settings(S);
verifyEqual(tc, S.group_files, {'ctrl', 'psych'});
S.analysis_name = "";                              % a string: none
verifyEqual(tc, check_settings(S).analysis_name, '');
end

function test_unequal_losses_between_groups(tc)
% recordings left out per group; a warning when the shares differ
S = struct('groups', {{'control', 'patient'}}, 'group_column', '', 'subs_info', '', 'id_regexp', '^([a-z]+[0-9]+)');
names = [compose("control%02d", 1:20), compose("patient%02d", 1:20)];
lost = false(1, 40);  lost([1, 21]) = true;
txt = evalc('note = group_counts(S, names, lost, ''no alpha peak'');');
verifySubstring(tc, txt, 'control 1 of 20 (5%), patient 1 of 20 (5%)');
verifyWarningFree(tc, @() group_counts(S, names, lost, 'no alpha peak'));
lost(21:32) = true;                                % 12 of 20 patients, 1 of 20 controls
verifyWarning(tc, @() group_counts(S, names, lost, 'no alpha peak'), 'group_counts:unequal');
verifyEmpty(tc, group_counts(S, names, false(1, 40), 'none'));
verifyNotEmpty(tc, note);
counts = group_counts_quietly(S, names, lost);       % the counts as stored
verifyEqual(tc, counts.group, ["control"; "patient"]);
verifyEqual(tc, counts.recordings, [20; 20]);
verifyEqual(tc, counts.left_out, [1; 12]);
verifyEqual(tc, counts.share_left_out, [0.05; 0.6], 'AbsTol', 1e-12);
[~, p] = fishertest([19 1; 8 12]);
verifyEqual(tc, counts.p_unequal, [p; p], 'AbsTol', 1e-12);
verifyEqual(tc, counts.reason, ["no alpha peak"; "no alpha peak"]);
[~, none] = group_counts(S, names, false(1, 40), 'none');
verifyEqual(tc, height(none), 0);
end

function counts = group_counts_quietly(S, names, lost) %#ok<INUSD> (used by evalc)
ws = warning('off', 'group_counts:unequal');
c = onCleanup(@() warning(ws));
[~, ~, counts] = evalc('group_counts(S, names, lost, ''no alpha peak'')');
end

function test_region_signals_checked_against_the_outputs(tc)
% the region time series (Scouts_*.mat) are read only with the outputs of
% the same stage 1 run: the same keys (since 1.4.0), or for files of
% earlier versions the same channels, regions and sampling rate
addpath(stage_folder(tc.TestData.root, 'EEG source connectivity'));
d = tempname;  mkdir(d);  c = onCleanup(@() rmdir(d, 's')); %#ok<NASGU>
f = fullfile(d, 'Scouts_eloreta_cap_atlas.mat');
verifyError(tc, @() check_scouts(f, struct()), 'check_scouts:missing');
src_data = ones(2, 10);  scouts_key = 'k1';  input_key = 'i1';
channels = {'Fz', 'Cz'};  roi_labels = {'a', 'b'};  srate = 100;
save(f, 'src_data', 'scouts_key', 'input_key', 'channels', 'roi_labels', 'srate');
Sc = check_scouts(f, struct('scouts_key', 'k1', 'input_key', 'i1'), {'src_data'});
verifyEqual(tc, Sc.src_data, src_data);
verifyError(tc, @() check_scouts(f, struct('scouts_key', 'k2', 'input_key', 'i1')), 'check_scouts:other_run');
verifyError(tc, @() check_scouts(f, struct('scouts_key', 'k1', 'input_key', 'i2')), 'check_scouts:other_run');
save(f, 'src_data', 'channels', 'roi_labels', 'srate');            % an earlier version: no key
old = struct('channels', {channels}, 'roi_labels', {roi_labels}, 'srate', 100);
verifyEqual(tc, check_scouts(f, old).src_data, src_data);
old.channels = {'Fz', 'Pz'};
verifyError(tc, @() check_scouts(f, old), 'check_scouts:other_run');
end

function test_key_without_the_inverses_not_computed(tc)
% the parameters of the inverse methods not computed for an output are not
% part of its key: eLORETA's outputs and region time series keep their keys
% when lcmv_lambda or the wMNE settings change, and not when eloreta_lambda
% does; the keys with every parameter (earlier code) are accepted
S = static_test_settings();
S.inv = {'eloreta', 'lcmv'};
S = check_settings(S);
[k, ~, acc] = settings_key(S, '', 'eloreta', 'alpha');
ks = settings_key(S, '', 'eloreta', '', 'scouts');
kl = settings_key(S, '', 'lcmv', 'alpha');
L = S;  L.lcmv_lambda = '10%';
W = S;  W.wmne.SNR = 2 * S.wmne.SNR;
E = S;  E.eloreta_lambda = 2 * S.eloreta_lambda;
for T = {L, W}
    [k2, ~, acc2] = settings_key(T{1}, '', 'eloreta', 'alpha');
    verifyEqual(tc, k2, k);
    verifyEqual(tc, settings_key(T{1}, '', 'eloreta', '', 'scouts'), ks);
    verifyNotEqual(tc, sort(acc2), sort(acc));                     % the earlier keys hold the parameter
end
verifyNotEqual(tc, settings_key(L, '', 'lcmv', 'alpha'), kl);      % LCMV's own parameter
verifyEqual(tc, settings_key(E, '', 'lcmv', 'alpha'), kl);
verifyNotEqual(tc, settings_key(E, '', 'eloreta', 'alpha'), k);
verifyNotEqual(tc, settings_key(E, '', 'eloreta', '', 'scouts'), ks);
verifyGreaterThan(tc, numel(acc), 1);
[~, ~, ~, V] = settings_key(S, '', 'eloreta', 'alpha');
verifyFalse(tc, isfield(V, 'lcmv_lambda') || isfield(V, 'wmne'));
verifyTrue(tc, isfield(V, 'eloreta_lambda'));
end

function test_aec_orth_regression_setting(tc)
% S.aec_orth_regression: 'recording' (default, left out of the key, so
% outputs made before the setting existed keep theirs) or 'window', part of
% the key only when aec_orth is computed; anything else stops
S = static_test_settings();
S = check_settings(S);
verifyEqual(tc, S.aec_orth_regression, 'recording');
k = settings_key(S, '', 'eloreta', 'alpha');
[~, ~, ~, V] = settings_key(S, '', 'eloreta', 'alpha');
verifyFalse(tc, isfield(V, 'aec_orth_regression'));
W = S;  W.aec_orth_regression = 'Window';
W = check_settings(W);
verifyEqual(tc, W.aec_orth_regression, 'window');
verifyNotEqual(tc, settings_key(W, '', 'eloreta', 'alpha'), k);
[~, ~, ~, VW] = settings_key(W, '', 'eloreta', 'alpha');
verifyEqual(tc, settings_changes(V, VW), {'aec_orth_regression'});   % told when outputs differ
N = S;  N.conn = {'wpli'};  N.state_conn = 'wpli';
kn = settings_key(N, '', 'eloreta', 'alpha');
N.aec_orth_regression = 'window';                  % aec_orth not computed: no effect
verifyEqual(tc, settings_key(N, '', 'eloreta', 'alpha'), kn);
B = S;  B.aec_orth_regression = 'piece';
verifyError(tc, @() check_settings(B), 'check_settings:aec_orth_regression');
end

function test_statistics_fingerprint_of_the_pipeline_files(tc)
% the provenance fingerprint of the statistics: the pipeline's own files,
% not a study's settings file or helper kept in the pipeline folder
root = tc.TestData.root;
d = dir(fullfile(root, '*.m'));
own = setdiff({d.name}, {'pipeline_settings.m', 'run_demo.m', 'run_static_demo.m'});
[~, code] = code_fingerprint(struct('root', root), 'statistics');
verifyNotEmpty(tc, code);
f = fullfile(tc.TestData.tmp, 'fingerprint_root');
mkdir(fullfile(f, '4- Analysis'));
c = onCleanup(@() rmdir(f, 's'));
write_text(fullfile(f, '4- Analysis', 'a.m'), 'function a, end');
for name = {'hash_text.m', 'band_edges.m'}
    copyfile(fullfile(root, name{1}), fullfile(f, name{1}));
end
[~, c0] = code_fingerprint(struct('root', f), 'statistics');
write_text(fullfile(f, 'settings_mystudy.m'), 'S = pipeline_settings();');
write_text(fullfile(f, 'my_helper.m'), 'function my_helper, end');
[~, c1] = code_fingerprint(struct('root', f), 'statistics');
verifyEqual(tc, c1, c0);                                   % a study's files: the same fingerprint
write_text(fullfile(f, 'hash_text.m'), 'function h = hash_text(t), h = t; end');
[~, c2] = code_fingerprint(struct('root', f), 'statistics');
verifyNotEqual(tc, c2, c0);                                % a pipeline file: another
% every pipeline file at the top of this folder is in code_fingerprint's list
src = fileread(fullfile(root, 'code_fingerprint.m'));
missing = own(~cellfun(@(n) contains(src, ['''' n '''']), own));
verifyEmpty(tc, missing, ['not in code_fingerprint''s list (pipeline_helpers): ' strjoin(missing, ', ') ...
    ' (a study''s own file: keep it outside the pipeline folder)']);
end

function write_text(file, text)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', text);
fclose(fid);
end
