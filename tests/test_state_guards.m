function tests = test_state_guards
%TEST_STATE_GUARDS Stops and warnings of the states (stage 3) and of the statistics that read them.
%   From the pipeline folder:  results = runtests('tests/test_state_guards.m')
%   Each test makes the situation a stop or a warning is there for and
%   checks that it is raised:
%   - states made from other stage 1 outputs than those there now (other
%     recordings, or outputs computed again since) stop the statistics;
%   - a whole-recording file of another run of stage 1 than the windows of
%     the same recording stops load_static;
%   - groups whose shares of the windows clustered differ from their shares
%     of the recordings give a warning, and S.fit_windows = 'equal' avoids it;
%   - a clustering cache that cannot be read is not used: it is computed
%     again and replaced;
%   - with dwPLI the language-network families are not tested (their
%     strength uses the positive part of the measure).
%   Stage 1 runs once, with windows (S.dynamic = true; eLORETA, alpha,
%   wPLI), on two recordings of static_test_recordings: the control's 60 s
%   and the first 30 s of the patient's, so that the control has about twice
%   the windows. Stage 3 runs with few numbers of states and restarts, the
%   number of states by the median vote, and no surrogate or continuum test.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'simulation'));
S = static_test_settings();
S.dynamic = true;
S.parallel = false;
S.conn = {'wpli'};
S.state_conn = 'wpli';
S.static_matrices = {'full'};
S.save_scouts = false;
S.NCs = 3:5;
S.reps = 3;
S.k_selection = 'median_vote';
S.null_test = struct('n_surrogates', 0, 'reps', 1);
S.continuum_test.n_null = 0;
S.label_sets = {'raw'};
S.sequence_features = false;
S = setup_toolboxes(S);
all_data = static_test_recordings(S);
tmp = tempname;
mkdir(tmp);
tc.TestData.tmp = tmp;                              % (teardownOnce removes it, also when setupOnce stops)
S.data = fullfile(tmp, 'data');
mkdir(fullfile(S.data, 'sub-control01'));
copyfile(fullfile(all_data, 'sub-control01'), fullfile(S.data, 'sub-control01'));
% the patient's recording (EDF): its first 30 s, in EEGLAB format
f = fullfile(all_data, 'sub-patient01', 'eeg', 'sub-patient01_task-rest_eeg.edf');
hdr = ft_read_header(f);
x = ft_read_data(f);
sim.write_eeg(fullfile(S.data, 'sub-patient01', 'eeg', 'sub-patient01_task-rest_eeg'), x(:, 1:30 * hdr.Fs), ...
    hdr.Fs, hdr.label, 'set');
copyfile(fullfile(all_data, 'participants.tsv'), S.data);
S.file_pattern = {'sub-*/eeg/*_eeg.set'};
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(S.data, 'participants.tsv');
S.id_column = 'participant_id';
S.results = fullfile(tmp, 'results');
evalc('run_all(S);');
tc.TestData.S = S;
end

function teardownOnce(tc)
if isfield(tc.TestData, 'tmp') && isfolder(tc.TestData.tmp), rmdir(tc.TestData.tmp, 's'); end
end

%% Helpers
function quiet(f)
% f() with its printed output hidden
evalc('f()');
end

function err = caught(f)
% the error f() throws (an error 'test_state_guards:none' when it throws none)
err = MException('test_state_guards:none', 'no error');
try
    f();
catch err
end
end

function err = stopped_by_warning(id, f)
% f() with the warning id turned into an error, so that f stops where it
% gives that warning: the error (identifier id, the warning's message), or
% an error 'test_state_guards:none' when f ran to its end without that
% warning
s = warning('query', id);
warning('error', id);
c = onCleanup(@() warning(s.state, id));
err = caught(f);
end

function f = static_file(results, rec)
% the whole-recording output of one recording (eLORETA, alpha)
d = dir(fullfile(results, 'Connectivity', 'cmats', rec, 'static_cmats_eloreta_*_alpha.mat'));
assert(isscalar(d), 'one static output of %s expected', rec);
f = fullfile(d.folder, d.name);
end

%% The states and their stage 1 outputs
function test_states_of_other_stage1_outputs_stop_the_statistics(tc)
% stage 3 stores with the states the recordings and the keys of the stage
% 1 outputs it clustered: states made from the outputs there now pass;
% states made from other recordings (one added since, one no longer there)
% or from an output computed again since (another key) stop the statistics
% (run_statistics, through check_state_outputs, which the scripts that
% read the states call too)
S = tc.TestData.S;
S.run_name = 'stage1_check';
tag = 'eloreta_alpha_wpli';
subs = {};  keys = {};
evalc('[subs, ~, ~, ~, keys] = stage1_outputs(S, ''eloreta'', ''alpha'');');
assertNumElements(tc, subs, 2);
res = fullfile(bns_run_dir(S), 'Results');
mkdir(res);
file = fullfile(res, ['CAT_IC_dyn_' tag '.mat']);
states = states_settings(S); %#ok<NASGU>
stage1 = struct('subjects', {subs}, 'keys', {keys}); %#ok<NASGU>
save(file, 'states', 'stage1');
verifyEqual(tc, caught(@() check_state_outputs(S, tag)).identifier, 'test_state_guards:none');
% a recording added since: the statistics stop before any test
stage1 = struct('subjects', {subs(1)}, 'keys', {keys(1)}); %#ok<NASGU>
save(file, 'states', 'stage1');
err = caught(@() quiet(@() run_statistics(S)));
verifyEqual(tc, err.identifier, 'run_statistics:states_stage1');
verifySubstring(tc, err.message, ['added since: ' subs{2}]);
% a recording no longer there
stage1 = struct('subjects', {[subs(:); {'sub-control09_task-rest_eeg'}]}, 'keys', {[keys(:); keys(1)]}); %#ok<NASGU>
save(file, 'states', 'stage1');
err = caught(@() check_state_outputs(S, tag));
verifyEqual(tc, err.identifier, 'run_statistics:states_stage1');
verifySubstring(tc, err.message, 'no longer there: sub-control09_task-rest_eeg');
% the same recordings, one of them computed again since
other = keys;
other{2} = ['0' other{2}(2:end)];
stage1 = struct('subjects', {subs}, 'keys', {other}); %#ok<NASGU>
save(file, 'states', 'stage1');
err = caught(@() check_state_outputs(S, tag));
verifyEqual(tc, err.identifier, 'run_statistics:states_stage1');
verifySubstring(tc, err.message, ['other stage 1 outputs of ' subs{2}]);
end

function test_static_file_of_another_stage1_run_stops(tc)
% with windows, the whole-recording matrices of a recording
% (static_cmats_*.mat) are checked through its windows' file (cmats_*.mat):
% a static file with another key, made by another run of stage 1 (an older
% one left next to newer windows), stops load_static, which would otherwise
% mix the matrices of two runs
S = tc.TestData.S;
D = [];
evalc('D = load_static(S, ''eloreta'', ''alpha'');');
verifyNumElements(tc, D.subs, 2);
S.results = fullfile(tc.TestData.tmp, 'stale');
copyfile(tc.TestData.S.results, S.results);
f = static_file(S.results, 'sub-patient01_task-rest_eeg');
w = load(f, 'info');
info = w.info;
info.settings_key = ['0' info.settings_key(2:end)]; %#ok<STRNU>
save(f, 'info', '-append');
err = caught(@() quiet(@() load_static(S, 'eloreta', 'alpha')));
verifyEqual(tc, err.identifier, 'load_static:stale');
verifySubstring(tc, err.message, 'sub-patient01_task-rest_eeg');
end

%% Stage 3
function test_unequal_windows_per_group_give_a_warning(tc)
% the control's 60 s give about twice the windows of the patient's 30 s:
% the groups' shares of the windows clustered (about 67% and 33%) differ
% from their shares of the recordings (50% each) by more than 10 points,
% and every window weighs the same in the clustering, so stage 3 warns
% before clustering (the run stops at the warning here)
S = tc.TestData.S;
S.run_name = 'windows';
err = stopped_by_warning('states:windows_per_group', @() quiet(@() compute_modkmeans_states_meta_crit(S)));
verifyEqual(tc, err.identifier, 'states:windows_per_group');
verifySubstring(tc, err.message, 'their shares of the recordings (control 50%, patient 50%)');
verifyMatches(tc, err.message, 'windows clustered \(control 6\d%, patient 3\d%\)');
end

function test_unreadable_cache_is_computed_again(tc)
% a clustering cache that cannot be read (a truncated file, as a crash
% during a save in place could leave) is not used: stage 3 warns, clusters
% again and replaces it by a complete file (saved under a temporary name,
% then renamed: none is left), and the states are made
S = tc.TestData.S;
S.run_name = 'cache';
tag = 'eloreta_alpha_wpli';
res = fullfile(bns_run_dir(S), 'Results');
mkdir(res);
cache = fullfile(res, ['modkmeans_' tag '.mat']);
fid = fopen(cache, 'w');
fwrite(fid, uint8('MATLAB 5.0 MAT-file, cut short'));
fclose(fid);
verifyWarning(tc, @() quiet(@() compute_modkmeans_states_meta_crit(S)), 'stage3:cache');
w = load(cache);
verifyTrue(tc, isfield(w, 'Res') && isfield(w, 'key'));
verifyNumElements(tc, w.Res.A_all, numel(S.NCs));         % the maps of every number of states
verifyEmpty(tc, dir(fullfile(res, '*.partial.mat')));
verifyTrue(tc, isfile(fullfile(res, ['CAT_IC_dyn_' tag '.mat'])));
end

%% The statistics
function test_language_networks_not_tested_with_dwpli(tc)
% the strength, share and laterality of the language networks use the
% positive part of the state measure; dwPLI is centred on 0 without
% coupling, so its positive part grows with the noise: with dwPLI the
% statistics leave the language families out and say so; with wPLI they
% are among the families. No stage 1 outputs and no states here (every
% family fails): the families the statistics ran are those of summary.csv
S = tc.TestData.S;
S.language_file = fullfile(stage_folder(S.root, 'Analysis'), ...
    'DK_atlas_and_core_and_extended_language_networks_EXTENDED_LISTS.xlsx');
S.state_free = false;  S.window_measures = false;  S.surrogate_variability = false;
S.duration_checks = false;  S.reliability = false;
S.run_name = 'language';
for m = {'dwpli', 'wpli'}
    S.conn = m;
    S.state_conn = m{1};
    S.results = fullfile(tc.TestData.tmp, ['language_' m{1}]);
    res = fullfile(bns_run_dir(S), 'Results');
    mkdir(res);
    writelines("", fullfile(res, ['language_GT_metrics_raw_eloreta_alpha_' m{1} '.mat']));   % as stage 3 names them
    log = statistics_log(S);
    T = readtable(fullfile(analysis_dir(S), 'Statistical analysis', 'summary.csv'), 'TextType', 'string');
    verifyTrue(tc, any(T.family == "microfeatures_raw"), m{1});
    if strcmp(m{1}, 'dwpli')
        verifySubstring(tc, log, 'Language networks not tested');
        verifyFalse(tc, any(contains(T.family, "language")), strjoin(T.family, ', '));
    else
        verifyFalse(tc, contains(log, 'Language networks not tested'));
        verifyTrue(tc, any(T.family == "language_raw"), strjoin(T.family, ', '));
        verifyTrue(tc, any(T.family == "static_language_full"), strjoin(T.family, ', '));
    end
end
end


function test_states_fitted_on_equal_windows(tc)
% S.fit_windows = 'equal': the clustering takes as many windows of the
% control's 60 s as the patient's 30 s have (drawn at random, in time
% order), so the groups' shares of the windows fitted equal their shares
% of the recordings (no warning); every window is then labelled with the
% maps (results.labels: all windows, the largest similarity to the maps),
% the clustering's own labels (results.Res) being those of the windows
% fitted, which keep their state; the backfitting covers every window
S = tc.TestData.S;
S.run_name = 'fit_equal';
S.fit_windows = 'equal';
s = warning('query', 'states:windows_per_group');
warning('error', 'states:windows_per_group');
c = onCleanup(@() warning(s.state, 'states:windows_per_group'));
quiet(@() compute_modkmeans_states_meta_crit(S));
tag = 'eloreta_alpha_wpli';
R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results');
r = R.results;
nt = r.sub_trials(:);
verifyGreaterThan(tc, max(nt), 1.5 * min(nt));      % the control has about twice the windows
verifyEqual(tc, r.fit_windows.per_recording(:), [min(nt); min(nt)]);
verifyEqual(tc, numel(r.fit_windows.windows), 2 * min(nt));
verifyNumElements(tc, r.labels, sum(nt));
k = find(r.evalCrit.optClu == S.NCs);
verifyNumElements(tc, r.Res.L_all{k}, 2 * min(nt));
fitted = r.labels(r.fit_windows.windows);
[~, new_number] = sort(r.state_order);
own = new_number(r.Res.L_all{k});
verifyGreaterThanOrEqual(tc, mean(fitted(:) == own(:)), 0.95);
verifyEqual(tc, accumarray(r.labels(:), 1, [size(r.maps, 3), 1])', sort(accumarray(r.labels(:), 1, ...
    [size(r.maps, 3), 1]), 'descend')');            % states numbered by the coverage of all windows
files = dir(fullfile(bns_run_dir(S), 'Results', ['backfitting_*_' tag '.mat']));
n = 0;
for i = 1:numel(files)
    B = load(fullfile(files(i).folder, files(i).name));
    f = fieldnames(B);
    n = n + sum(cellfun(@numel, B.(f{startsWith(f, 'ind_tw_')})));
end
verifyEqual(tc, n, sum(nt));                        % every window of both recordings
% the same draw again; 'all' and recordings of equal length: every window
F1 = fit_window_selection(nt, 'equal', S.seed);
verifyEqual(tc, find(F1.selected), r.fit_windows.windows(:));
verifyTrue(tc, all(cellfun(@issorted, F1.index)));
verifyTrue(tc, fit_window_selection(nt, 'all', S.seed).all);
verifyTrue(tc, fit_window_selection([40; 40], 'equal', S.seed).all);
F2 = fit_window_selection([40; 50; 60], 30, 1);
verifyEqual(tc, F2.per_recording, [30; 30; 30]);
verifyEqual(tc, fit_window_selection([40; 50; 60], 100, 1).per_recording, [40; 40; 40]);   % capped
verifyNotEqual(tc, find(fit_window_selection([40; 50; 60], 30, 2).selected), find(F2.selected));
verifyError(tc, @() fit_window_selection(nt, 'half', 1), 'fit_window_selection:setting');
end

function log = statistics_log(S) %#ok<INUSD> (used by evalc)
% run_statistics' printed output (its warnings hidden)
ws = warning('off', 'all');
c = onCleanup(@() warning(ws));
log = evalc('run_statistics(S);');
end
