function tests = test_static_settings
%TEST_STATIC_SETTINGS The settings of the static-only mode (S.dynamic = false) and their checks.
%   From the pipeline folder:  results = runtests('tests/test_static_settings.m')
%   Also the check of the toolboxes by content (toolbox_check).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.root = root;
end

function test_defaults_of_a_static_run(tc)
S = check_settings(static_test_settings());
verifyFalse(tc, S.dynamic);
verifyEqual(tc, S.static_measures, {'wpli', 'aec_orth'});      % every measure of S.conn
verifyEqual(tc, S.static_matrices, {'full'});                  % as static_test_settings sets it
S = static_test_settings();
S.static_matrices = {};                                        % the default: the whole recording
verifyEqual(tc, check_settings_quietly(S).static_matrices, {'full'});
verifyEqual(tc, S.static_families, {'global', 'networks', 'regions', 'power'});
S = static_test_settings();
S.state_conn = 'plv';                                          % not in S.conn: no states anyway
S = check_settings(S);
verifyEqual(tc, S.state_conn, 'wpli');
verifyEqual(tc, S.co, 1);
S = static_test_settings();
S.dynamic = 0;                                                 % 0 / 1 accepted
verifyFalse(tc, check_settings(S).dynamic);
end

function test_the_default_follows_the_folder(tc)
% S.dynamic left out: true where the folder of the states is, false in a
% static-only pipeline; true there is refused
S = rmfield(static_test_settings(), 'dynamic');
has_states = ~isempty(stage_folder(tc.TestData.root, 'Dynamic connectivity'));
if has_states
    S.save_scouts = true;
    verifyTrue(tc, check_settings(S).dynamic);
else
    verifyFalse(tc, check_settings(S).dynamic);
    S.dynamic = true;
    verifyError(tc, @() check_settings(S), 'check_settings:dynamic');
end
end

function test_errors_name_the_field(tc)
S = static_test_settings();
S.static_matrices = {'full', 'windows'};
verifyError(tc, @() check_settings(S), 'check_settings:static_matrices');
S.static_matrices = {'full', 'full'};
verifyError(tc, @() check_settings(S), 'check_settings:static_matrices');
S = static_test_settings();
S.static_measures = {'plv'};
verifyError(tc, @() check_settings(S), 'check_settings:static_measures');
S = static_test_settings();
S.static_families = {'global', 'modularity'};
verifyError(tc, @() check_settings(S), 'check_settings:static_families');
S = static_test_settings();
S.dynamic = 'no';
verifyError(tc, @() check_settings(S), 'check_settings:dynamic');
S = static_test_settings();
S.run_name = '../elsewhere';
verifyError(tc, @() check_settings(S), 'check_settings:run_name');
S = static_test_settings();
S.static_familes = {'global'};                                 % misspelled: stops, naming the field
verifyError(tc, @() check_settings(S), 'check_settings:unknown');
end

function test_settings_of_the_windows_are_reported(tc)
% static only: a setting of the windows or the states changed from its
% default is not used, and the warning says which; the template's values,
% and the window settings that the filter's 'window' rule reads, are not reported
verifyWarningFree(tc, @() check_settings(static_test_settings()));
S = pipeline_settings();
S.dynamic = false;                                 % every measure of S.conn tested,
S.conn = union(S.conn, {'plv'}, 'stable');         % PLV among them (a template may have none):
verifyWarning(tc, @() check_settings_quietly(S), 'check_settings:leakage');   % the leakage warning
S.conn = setdiff(S.conn, {'plv'}, 'stable');
verifyWarningFree(tc, @() check_settings_quietly(S));        % (the window mean's windows: test_window_mean_of_a_static_run)
S = static_test_settings();
S.NCs = 4:8;
S.window_overlap = 0.75;
verifyWarning(tc, @() check_settings(S), 'check_settings:not_used');
txt = evalc('check_settings(S);');
verifySubstring(tc, txt, 'S.window_overlap, S.NCs');
S = static_test_settings();
S.filter_transition = 'window';
S.window_cycles = 5;
verifyWarningFree(tc, @() check_settings(S));
S.filter_transition = 'brainstorm';
verifyWarning(tc, @() check_settings(S), 'check_settings:not_used');
end

function test_window_mean_of_a_static_run(tc)
% static only, S.static_matrices with 'window_mean': accepted; the window
% settings are used then (not reported); a warning when the windows are
% longer than the shortest piece kept (S.min_segment)
S = static_test_settings();
S.static_matrices = {'full', 'window_mean'};
S.min_segment = 6;                                             % the AEC windows (6 s) fit
S.window_overlap = 0.75;  S.aec_step = 1;  S.window_cycles = 4;
S = verifyWarningFree(tc, @() check_settings(S));
verifyEqual(tc, S.static_matrices, {'full', 'window_mean'});
S = static_test_settings();
S.static_matrices = 'window_mean';                             % one name: a cell
verifyEqual(tc, check_settings_quietly(S).static_matrices, {'window_mean'});
S.min_segment = 4;                                             % the default: shorter than the AEC windows
verifyWarning(tc, @() check_settings(S), 'check_settings:window_vs_segment');
txt = evalc('check_settings(S);');
verifySubstring(tc, txt, 'The windows of aec_orth (up to 6 s)');
S.conn = {'wpli'};  S.state_conn = 'wpli';                     % phase only, 6 cycles of 10 Hz: 0.6 s
verifyWarningFree(tc, @() check_settings(S));
S.window_length = 5;                                           % fixed windows of 5 s
verifyWarning(tc, @() check_settings(S), 'check_settings:window_vs_segment');
txt = evalc('check_settings(S);');
verifySubstring(tc, txt, 'The windows of wpli (up to 5 s)');
S.static_matrices = {'full'};                                  % no window mean: the window settings unused
verifyWarning(tc, @() check_settings(S), 'check_settings:not_used');
end

function test_windows_of_one_measure(tc)
% S.measure_windows: measures of S.conn only, the settings of
% their kind, values in range; the window warning reads each measure's
% windows; not used without windows; another stage 1 key only when windows
% are computed, whatever the order of the fields
S = static_test_settings();
S.static_matrices = {'window_mean'};
S.min_segment = 10;
S.measure_windows = struct('wpli', struct('window_length', 2), 'aec_orth', struct('aec_window', 8, 'aec_step', 1));
C = verifyWarningFree(tc, @() check_settings(S));
verifyEqual(tc, C.measure_windows, S.measure_windows);
bad = {struct('plv', struct('window_length', 2)), ...          % not in S.conn
    struct('wpli', struct('aec_window', 2)), ...               % an AEC setting for a phase measure
    struct('aec_orth', struct('window_length', 2)), ...        % and the other way round
    struct('wpli', struct('window_overlap', 1)), ...
    struct('wpli', struct('window_cycles', 0)), ...
    struct('aec_orth', struct('aec_step', -1)), ...
    struct('wpli', struct()), struct('wpli', 2), 'wpli'};
for i = 1:numel(bad)
    S2 = S;  S2.measure_windows = bad{i};
    verifyError(tc, @() check_settings(S2), 'check_settings:measure_windows', sprintf('case %d', i));
end
S2 = S;  S2.measure_windows = [];                               % [] = none
verifyEqual(tc, check_settings(S2).measure_windows, struct());
S2 = S;  S2.min_segment = 4;  S2.measure_windows = struct('aec_orth', struct('aec_window', 3));
verifyWarningFree(tc, @() check_settings(S2));                  % AEC windows of 3 s, wPLI of 0.6 s
S2.measure_windows.wpli = struct('window_length', 5);
verifyWarning(tc, @() check_settings(S2), 'check_settings:window_vs_segment');
txt = evalc('check_settings(S2);');
verifySubstring(tc, txt, 'The windows of wpli (up to 5 s)');
S2 = S;  S2.static_matrices = {'full'};                         % no windows: not used
verifyWarning(tc, @() check_settings(S2), 'check_settings:not_used');
txt = evalc('check_settings(S2);');
verifySubstring(tc, txt, 'S.measure_windows');
key = @(X) settings_key(check_settings_quietly(X), '', 'eloreta', 'alpha');
k0 = key(setfield(S, 'measure_windows', struct()));
km = key(S);
verifyNotEqual(tc, km, k0);
S3 = S;  S3.measure_windows = struct('aec_orth', struct('aec_step', 1, 'aec_window', 8), 'wpli', struct('window_length', 2));
verifyEqual(tc, key(S3), km);                                   % the same settings in another order
w = warning('off', 'check_settings:not_used');
c = onCleanup(@() warning(w));
verifyEqual(tc, key(S2), key(setfield(S2, 'measure_windows', struct())));   % no windows: no effect on the key
if ~isempty(stage_folder(tc.TestData.root, 'Dynamic connectivity'))   % with the states: the state measure's windows
    Sd = S;  Sd.dynamic = true;  Sd.save_scouts = true;  Sd.min_segment = 4;
    Sd.measure_windows = struct('wpli', struct('window_length', 5));
    verifyWarning(tc, @() check_settings(Sd), 'check_settings:window_vs_segment');
    verifyNotEqual(tc, key(Sd), key(setfield(Sd, 'measure_windows', struct())));
end
end

function S = check_settings_quietly(S)
w = warning('off', 'check_settings:window_vs_segment');
c = onCleanup(@() warning(w));
S = check_settings(S);
end

function test_simulation_needs_the_whole_recording(tc)
% run_static_simulation (and run_static_demo) report on the whole-recording
% results: with the window mean only it stops at once, before simulating,
% instead of after stage 1 and the statistics on a missing file
addpath(fullfile(tc.TestData.root, 'simulation'));
S = static_test_settings();
S.static_matrices = {'window_mean'};
verifyError(tc, @() run_static_simulation(tempname, struct(), S), 'run_static_simulation:full');
verifyNotEmpty(tc, regexp(fileread(fullfile(tc.TestData.root, 'run_static_demo.m')), ...
    'S\.static_matrices = \{''full''\};', 'once'));          % the demo asks for the whole recording
end

function test_outputs_folder(tc)
S = check_settings(static_test_settings());
verifyEqual(tc, analysis_dir(S), fullfile(S.results, 'Statistics', 'test'));
S.run_name = '';
verifyEqual(tc, analysis_dir(S), fullfile(S.results, 'Statistics', 'main'));
end

function test_keys_follow_the_settings(tc)
% stage 1 outputs depend on S.dynamic and S.reliability_block (what is
% computed and saved), not on the statistics
S = check_settings(static_test_settings());
k = settings_key(S, '', 'eloreta', 'alpha');
S2 = S;  S2.reliability_block = 5;
verifyNotEqual(tc, settings_key(S2, '', 'eloreta', 'alpha'), k);
S2 = S;  S2.n_perm = 10;  S2.static_families = {'global'};  S2.nbs.perms = 10;
verifyEqual(tc, settings_key(S2, '', 'eloreta', 'alpha'), k);
if ~isempty(stage_folder(tc.TestData.root, 'Dynamic connectivity'))
    S2 = S;  S2.dynamic = true;
    verifyNotEqual(tc, settings_key(S2, '', 'eloreta', 'alpha'), k);
end
% the window mean of a static run: another key; its outputs hold the
% whole-recording matrices too, so a run without it accepts them (not the
% other way round)
Sw = S;  Sw.static_matrices = {'full', 'window_mean'};
[kw, ~, acc_w] = settings_key(Sw, '', 'eloreta', 'alpha');
[~, ~, acc] = settings_key(S, '', 'eloreta', 'alpha');
verifyNotEqual(tc, kw, k);
verifyEqual(tc, acc{1}, k);
verifyTrue(tc, ismember(kw, acc));
verifyFalse(tc, ismember(k, acc_w));
Sw.static_matrices = {'window_mean'};                          % the same outputs: the same key
verifyEqual(tc, settings_key(Sw, '', 'eloreta', 'alpha'), kw);
end

function test_dwpli_settings(tc)
% dwPLI (FieldTrip's debiased wPLI, epochs of 6 cycles as trials,
% windows of epochs): its epochs are checked before stage 1 (a
% band without a Fourier frequency of the epochs, windows of fewer than 10
% epochs: errors), unused settings give a warning, and they enter the key
% of runs with dwPLI only
S = check_settings(static_test_settings());
verifyEqual(tc, [S.dwpli_epoch_cycles, numel(S.dwpli_epoch_length)], [6, 0]);
Sd = static_test_settings();  Sd.conn = {'wpli', 'dwpli'};
Sd.static_matrices = {'full', 'window_mean'};
verifyWarningFree(tc, @() check_settings_quietly(Sd));
T = Sd;  T.dwpli_epoch_cycles = 0;
verifyError(tc, @() check_settings(T), 'check_settings:dwpli');
T = Sd;  T.dwpli_epoch_length = 0.15;                         % one Fourier frequency every 6.7 Hz: none in 7-13 Hz
verifyError(tc, @() check_settings(T), 'check_settings:dwpli');
T = Sd;  T.measure_windows = struct('dwpli', struct('window_length', 5));   % 8 epochs of 0.6 s
verifyError(tc, @() check_settings_quietly(T), 'check_settings:dwpli');
T.static_matrices = {'full'};                                 % no windows: the epochs of the whole recording only
w = warning('off', 'check_settings:not_used');
c = onCleanup(@() warning(w));
verifyWarningFree(tc, @() check_settings_quietly(T));
clear c
T = static_test_settings();  T.dwpli_epoch_cycles = 8;         % no dwPLI: not used
verifyWarning(tc, @() check_settings(T), 'check_settings:not_used');
key = @(X) settings_key(check_settings_quietly(X), '', 'eloreta', 'alpha');
w = warning('off', 'check_settings:not_used');
c = onCleanup(@() warning(w));
verifyEqual(tc, key(T), key(static_test_settings()));         % without dwPLI: the key unchanged
T = Sd;  T.dwpli_epoch_cycles = 8;
verifyNotEqual(tc, key(T), key(Sd));
T = Sd;  T.dwpli_epoch_length = 0.6;                          % 0.6 s = 6 cycles of 10 Hz, but given in seconds
verifyNotEqual(tc, key(T), key(Sd));
end

function test_static_defaults_follow_the_template(tc)
% a static-only run without S.filter_transition or S.min_segment gets
% those of the static template (the static-only pipeline_settings): Brainstorm's
% transition widths and pieces of at least 6 s; given values are kept
S = rmfield(static_test_settings(), {'filter_transition', 'min_segment'});
S = check_settings(S);
verifyEqual(tc, string(S.filter_transition), "brainstorm");
verifyEqual(tc, S.min_segment, 6);
S = static_test_settings();  S.min_segment = 4;  S.filter_transition = 'window';
w = warning('off', 'check_settings:window_vs_segment');
c = onCleanup(@() warning(w));
S = check_settings(S);
verifyEqual(tc, [string(S.filter_transition), S.min_segment], ["window", "4"]);
end

function test_lcmv_kappa_setting(tc)
% S.lcmv_kappa: [] (default), 'rank' or a number; in the key only when set
% and LCMV is computed
S = check_settings(static_test_settings());
verifyEmpty(tc, S.lcmv_kappa);
T = static_test_settings();  T.lcmv_kappa = "rank";
verifyEqual(tc, check_settings(T).lcmv_kappa, 'rank');
T.lcmv_kappa = 30;
verifyEqual(tc, check_settings(T).lcmv_kappa, 30);
for bad = {0, 2.5, 'all'}
    T.lcmv_kappa = bad{1};
    verifyError(tc, @() check_settings(T), 'check_settings:range');
end
key = @(X) settings_key(check_settings(X), '', X.inv{1}, 'alpha');
T = static_test_settings();  T.lcmv_kappa = 'rank';
verifyEqual(tc, key(T), key(static_test_settings()));          % eLORETA only: unchanged
L = static_test_settings();  L.inv = {'lcmv'};
T = L;  T.lcmv_kappa = 'rank';
verifyNotEqual(tc, key(T), key(L));
T.lcmv_kappa = [];
verifyEqual(tc, key(T), key(L));
end

function test_dwpli_with_bands_anchored_on_the_iaf(tc)
% dwPLI in a band anchored on the IAF: its epochs are cycles of the band's
% centre at IAF 10 Hz, the same in every recording (cycles_centre), so no
% warning
S = static_test_settings();  S.conn = {'wpli', 'dwpli'};  S.static_matrices = {'full'};
S.bands = struct('name', {'alpha', 'ialpha'}, 'fmin', {7, 'iaf-2'}, 'fmax', {13, 'iaf+2'});
verifyWarningFree(tc, @() check_settings(S));
o = struct('band_ref', [8 12]);
verifyEqual(tc, connectivity.dwpli_epoch(500, 7.2, 11.2, o).seconds, ...
    connectivity.dwpli_epoch(500, 9.1, 13.1, o).seconds);
verifyEqual(tc, connectivity.dwpli_epoch(500, 7.2, 11.2, o).seconds, 0.6);
end

function test_scout_function(tc)
% S.scout_function: 'mean' by default, Brainstorm's five functions only;
% the free orientation needs 'pca'; power and RMS with phase measures give
% a warning; the mean adds nothing to the settings key, any other
% function changes it
S = check_settings(static_test_settings());
verifyEqual(tc, S.scout_function, 'mean');
k = settings_key(S, '', 'eloreta', 'alpha');
verifyEqual(tc, settings_key(rmfield(S, 'scout_function'), '', 'eloreta', 'alpha'), k);
keys = strings(1, 4);
fun = {'pca', 'max', 'power', 'rms'};
for i = 1:4
    S2 = static_test_settings();  S2.scout_function = upper(fun{i});   % any case
    S2.conn = {'aec_orth'};                                              % amplitude only: no warning
    S2 = verifyWarningFree(tc, @() check_settings(S2));
    verifyEqual(tc, S2.scout_function, fun{i});
    S2.conn = S.conn;
    keys(i) = string(settings_key(S2, '', 'eloreta', 'alpha'));
end
verifyEqual(tc, numel(unique([keys, string(k)])), 5);
S2 = static_test_settings();  S2.scout_function = 'median';
verifyError(tc, @() check_settings(S2), 'check_settings:scout_function');
S2 = static_test_settings();  S2.orientation = 'free';
verifyError(tc, @() check_settings(S2), 'check_settings:scout_function');
S2.scout_function = 'pca';
verifyWarningFree(tc, @() check_settings(S2));
for f = {'power', 'rms'}
    S2 = static_test_settings();  S2.scout_function = f{1};             % with wPLI
    verifyWarning(tc, @() check_settings(S2), 'check_settings:scout_function');
end
S2 = static_test_settings();  S2.scout_function = 'max';
verifyWarningFree(tc, @() check_settings(S2));
end

function test_lists_names_and_fields_checked(tc)
% stopped before any computation: a list that names families or files
% with an entry twice (S.inv, S.static_measures, S.static_families), two
% comparisons whose names are the same as file names, a misspelled field
% inside a settings struct, a number of NBS permutations that is not an
% integer, and a band at or above the Nyquist frequency of S.resample
S = static_test_settings();  S.inv = {'eloreta', 'eloreta'};
verifyError(tc, @() check_settings_quietly(S), 'check_settings:inv');
S = static_test_settings();  S.static_measures = {'wpli', 'wpli'};
verifyError(tc, @() check_settings_quietly(S), 'check_settings:static_measures');
S = static_test_settings();  S.static_families = {'global', 'global'};
verifyError(tc, @() check_settings_quietly(S), 'check_settings:static_families');
S = static_test_settings();
S.comparisons = [S.comparisons, S.comparisons];
S.comparisons(2).name = 'Patient / control';                  % 'patient_control' as a file name
verifyError(tc, @() check_settings_quietly(S), 'check_settings:names');
S = static_test_settings();  S.nbs = struct('thresh', 3.1, 'perm', 100, 'size', 'extent');
verifyError(tc, @() check_settings_quietly(S), 'check_settings:unknown');
S = static_test_settings();  S.nbs = struct('thresh', 3.1, 'perms', 100.5, 'size', 'extent');
verifyError(tc, @() check_settings_quietly(S), 'check_settings:nbs');
S = static_test_settings();  S.resample = 80;
S.bands = struct('name', 'gamma', 'fmin', 30, 'fmax', 45);
verifyError(tc, @() check_settings_quietly(S), 'check_settings:nyquist');
end

function test_settings_of_the_states_not_used(tc)
% a static run warns about the settings of the states set to other values
% (also the language lists and S.state_conn), not about the per-group file
% names that check_settings fills in itself
S = static_test_settings();
S.language_file = 'language_lists.csv';
lastwarn('');
w = warning('off', 'check_settings:window_vs_segment');
c = onCleanup(@() warning(w));
evalc('check_settings(S);');
[msg, id] = lastwarn();
verifyEqual(tc, id, 'check_settings:not_used');
verifySubstring(tc, msg, 'S.language_file');
verifyFalse(tc, contains(msg, 'S.group_files'));
verifyTrue(tc, all(ismember({'state_conn', 'language_file', 'group_files'}, unused_settings(check_settings_quietly(S)))));
end

function test_groups_from_the_longest_prefix(tc)
% groups taken from the IDs (no group column): the longest group name an ID
% starts with, case ignored, so C and CHR are told apart; 0 for none
g = prefix_groups(["CHR_01", "c_02", "CHR03", "X_04", "chr_05"], {'C', 'CHR'});
verifyEqual(tc, g, [2; 1; 2; 0; 2]);
verifyEqual(tc, prefix_groups(["CHR_01", "C_02"], {'CHR', 'C'}), [1; 2]);   % whatever the order
end

function test_toolbox_versions_by_content(tc)
% toolbox_check compares the toolboxes on the path by content with the
% versions validated with the pipeline (toolbox_reference.json): FieldTrip
% (the commit, or the validation copy listed as equivalent) and its files
% of the debiased wPLI are the validated ones; an edited copy first on the
% path is reported as different; a version listed as equivalent is
% reported so
S = setup_toolboxes(static_test_settings());
R = toolbox_check(S);
verifyTrue(tc, ismember(R.status(R.toolbox == "fieldtrip"), ["validated", "equivalent"]));
verifyEqual(tc, R.status(R.toolbox == "fieldtrip_dwpli"), "validated");
M = toolbox_manifest();
m = M(strcmp({M.name}, 'fieldtrip_dwpli'));
src = fileparts(fileparts(which('ft_connectivity_wpli')));
d = tempname;
for f = m.files
    mkdir(fileparts(fullfile(d, f{1})));
    copyfile(fullfile(src, f{1}), fullfile(d, f{1}));
end
c = onCleanup(@() remove_copy(fullfile(d, 'connectivity'), d));
fid = fopen(fullfile(d, 'connectivity', 'ft_connectivity_wpli.m'), 'a');
fprintf(fid, '\n%% edited\n');
fclose(fid);
addpath(fullfile(d, 'connectivity'), '-begin');
R = toolbox_check(S);
verifyEqual(tc, R.status(R.toolbox == "fieldtrip_dwpli"), "differs");
fp = R.fingerprint(R.toolbox == "fieldtrip_dwpli");
ref = jsondecode(fileread(fullfile(S.root, 'toolbox_reference.json')));
ref.equivalent = struct('fieldtrip_dwpli', struct('fingerprint', char(fp), 'version', 'test', 'recorded', '2026-11-26'));
j = tempname;  mkdir(j);
cj = onCleanup(@() rmdir(j, 's'));
fid = fopen(fullfile(j, 'toolbox_reference.json'), 'w');  fwrite(fid, jsonencode(ref));  fclose(fid);
T = S;  T.root = j;
R = toolbox_check(T);
verifyEqual(tc, R.status(R.toolbox == "fieldtrip_dwpli"), "equivalent");
end

function test_toolbox_folders_checked_whole(tc)
% FieldTrip's fileio, inverse and forward and Brainstorm's toolbox/math and
% toolbox/core are checked whole (toolbox_manifest: folders): a reader of
% fileio that stage 1 does not run, edited, makes FieldTrip differ while
% the fingerprint of its listed files (that of the keys before 1.5.0) stays
% the same. Stage 1 keys made with the listed files' fingerprints (outputs
% before 1.5.0) are accepted while the folders are the validated ones
% (files_accepted), not once they differ
S = setup_toolboxes(static_test_settings());
R = toolbox_check(S);
ref = jsondecode(fileread(fullfile(S.root, 'toolbox_reference.json')));
for name = ["fieldtrip", "brainstorm"]
    r = R(R.toolbox == name, :);
    verifyTrue(tc, ismember(r.status, ["validated", "equivalent"]));
    verifyEqual(tc, r.files_fingerprint, string(ref.files_before_1_5_0.(name)));
    verifyEqual(tc, r.files_accepted, r.files_fingerprint);
    verifyNotEqual(tc, r.fingerprint, r.files_fingerprint);
    verifyEqual(tc, S.versions.files_fingerprints.(name), char(r.files_fingerprint));
end
% a stage 1 key of before 1.5.0 is accepted
band = S.bands(1).name;
[key, ~, accepted] = settings_key(S, '', S.inv{1}, band);
S0 = S;
S0.versions.fingerprints.fieldtrip = S.versions.files_fingerprints.fieldtrip;
S0.versions.fingerprints.brainstorm = S.versions.files_fingerprints.brainstorm;
S0.versions = rmfield(S0.versions, 'files_fingerprints');
key0 = settings_key(S0, '', S.inv{1}, band);
verifyNotEqual(tc, key0, key);
verifyTrue(tc, ismember(key0, accepted));
% FieldTrip with an edited reader in fileio (not run by stage 1): differs,
% its listed files the same, no key of before 1.5.0 accepted
M = toolbox_manifest();
m = M(strcmp({M.name}, 'fieldtrip'));
verifyFalse(tc, ismember('fileio/private/read_neuralynx_ncs.m', m.files));
src = fileparts(which('ft_defaults'));
d = tempname;
for f = m.files
    if ~isfolder(fileparts(fullfile(d, f{1}))), mkdir(fileparts(fullfile(d, f{1}))); end
    copyfile(fullfile(src, f{1}), fullfile(d, f{1}));
end
for f = m.folders
    copyfile(fullfile(src, f{1}), fullfile(d, f{1}));
end
addpath(d, '-begin');
c = onCleanup(@() remove_copy(d, d));
fid = fopen(fullfile(d, 'fileio', 'private', 'read_neuralynx_ncs.m'), 'a');
fprintf(fid, '\n%% edited\n');
fclose(fid);
R1 = toolbox_check(S);
r1 = R1(R1.toolbox == "fieldtrip", :);
verifyEqual(tc, r1.root, string(d));
verifyEqual(tc, r1.status, "differs");
verifyEqual(tc, r1.files_fingerprint, R.files_fingerprint(R.toolbox == "fieldtrip"));
verifyEqual(tc, r1.files_accepted, "");
S1 = S;
S1.versions.fingerprints.fieldtrip = char(r1.fingerprint);
S1.versions.files_fingerprints = rmfield(S1.versions.files_fingerprints, 'fieldtrip');
[key1, ~, accepted1] = settings_key(S1, '', S.inv{1}, band);
verifyNotEqual(tc, key1, key);
verifyFalse(tc, ismember(key0, accepted1));
end

function remove_copy(on_path, d)
rmpath(on_path);
rmdir(d, 's');
end
