function tests = test_settings
%TEST_SETTINGS Tests of the validation of the settings (check_settings).
%   From the pipeline folder:  results = runtests('tests');  table(results)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.S = pipeline_settings();
end

function test_nbs_settings(tc)
% The NBS size is checked (NBS 1.2 compares 'Intensity' exactly, so
% any other spelling would silently give the extent) and stored in lower case
S = tc.TestData.S;
S.nbs.size = 'Intensity';
verifyEqual(tc, check_settings(S).nbs.size, 'intensity');
S.nbs.size = 'intensty';
verifyError(tc, @() check_settings(S), 'check_settings:nbs');
S.nbs.size = 'extent';  S.nbs.perms = 0;
verifyError(tc, @() check_settings(S), 'check_settings:nbs');
end

function test_unknown_settings_are_rejected(tc)
% A misspelled setting is an error that names it and suggests the known
% field (otherwise its default would be used without a message)
S = tc.TestData.S;
S.minTim = 3;
verifyError(tc, @() check_settings(S), 'check_settings:unknown');
try
    check_settings(S);
catch err
    verifySubstring(tc, err.message, 'did you mean S.minTime?');
end
S = rmfield(S, 'minTim');
S.run_name = 'mine';  S.stop_on_error = true;          % optional fields without defaults are known
verifyEqual(tc, check_settings(S).run_name, 'mine');
S2 = check_settings(check_settings(S));                 % fields added by the check are known too
verifyEqual(tc, S2.co, find(strcmp(S2.conn, S2.state_conn)));
end

function test_numbers_of_states_and_ranges(tc)
% S.NCs sorted and consecutive; numbers in their ranges; band names
% usable in file names and unique
S = tc.TestData.S;
for bad = {[3 5 7], [7 6 5 4], [2.5 3.5 4.5], [1 2 3]}
    S.NCs = bad{1};
    verifyError(tc, @() check_settings(S), 'check_settings:NCs');
end
S.NCs = 3:7;
verifyEqual(tc, check_settings(S).NCs, 3:7);
for bad = {8, 4.5, [3 5]}                                % S.k_fixed: one of S.NCs
    T = S;  T.k_fixed = bad{1};
    verifyError(tc, @() check_settings(T), 'check_settings:k_fixed');
end
T = S;  T.k_fixed = 5;
verifyEqual(tc, check_settings(T).k_fixed, 5);
verifyNotEqual(tc, bns_run_dir(check_settings(T)), bns_run_dir(check_settings(S)));   % own run folder
verifyEqual(tc, bns_run_dir(check_settings(S)), bns_run_dir(check_settings(setfield(S, 'k_fixed', []))));   %#ok<SFLD> unset: the same folder as without it
verifyError(tc, @() check_settings(setfield(S, 'k_alternatives', -0.1)), 'check_settings:k_alternatives');   %#ok<SFLD>
for f = {'window_overlap', 1.2; 'alpha', 0; 'n_perm', 99.5; 'edge_trim', -1; 'minTime', -2; 'seed', 'x'}'
    T = S;  T.(f{1}) = f{2};
    verifyError(tc, @() check_settings(T), ?MException, f{1});
end
T = S;  T.bands(end + 1) = T.bands(1);                 % the same band name twice
verifyError(tc, @() check_settings(T), 'check_settings:bands');
T = S;  T.bands(1).name = 'beta 1';
verifyError(tc, @() check_settings(T), 'check_settings:bands');
T = S;  T.label_sets = {'smooth'};
verifyError(tc, @() check_settings(T), 'check_settings:label_sets');
end

function test_toolbox_versions_are_checked(tc)
% the toolboxes are compared by content with the versions validated with
% the pipeline (toolbox_reference.json), or their published equivalents
% (modkmeans and CVIK fetched by tools/fetch_toolboxes.sh); an edited copy
% first on the path is reported as different, with a warning naming it
% (BCT here: setup_toolboxes puts the included NBS first on the path)
S = tc.TestData.S;
S = setup_toolboxes(S);
R = S.versions.toolboxes;
verifyTrue(tc, all(ismember(R.status(R.toolbox ~= "restingiaf"), ["validated", "equivalent"])));
verifyTrue(tc, isfield(S.versions.fingerprints, 'fieldtrip'));
verifyEqual(tc, R.status(R.toolbox == "fieldtrip_dwpli"), "validated");   % ft_connectivity_wpli, ft_specest_mtmfft
d = tempname;  mkdir(d);
c = onCleanup(@() cleanup_path(d));
copyfile(fullfile(fileparts(which('clustering_coef_wu')), '*.m'), d);
txt = fileread(fullfile(d, 'clustering_coef_wu.m'));
fid = fopen(fullfile(d, 'clustering_coef_wu.m'), 'w');  fwrite(fid, [txt newline '% edited']);  fclose(fid);
addpath(d, '-begin');
R = toolbox_check(S);
verifyEqual(tc, R.status(R.toolbox == "bct"), "differs");
verifyWarning(tc, @() setup_toolboxes(tc.TestData.S), 'setup_toolboxes:version');
T = tc.TestData.S;  T.toolbox_check = 'error';
verifyError(tc, @() setup_toolboxes(T), 'setup_toolboxes:version');
T.toolbox_check = 'never';
verifyError(tc, @() check_settings(T), 'check_settings:toolbox_check');
end

function cleanup_path(d)
rmpath(d);
rmdir(d, 's');
end

function test_continuum_test_and_state_free_settings(tc)
% S.continuum_test: every field, known null kinds, n_null 0 = no test;
% S.state_free and S.spectral_profile true or false (the latter true when
% not set)
S = tc.TestData.S;
verifyEqual(tc, check_settings(S).continuum_test.nulls, {'recording', 'pooled'});
S.continuum_test.nulls = {'recording', 'shuffled'};
verifyError(tc, @() check_settings(S), 'check_settings:continuum_test');
S.continuum_test.nulls = 'pooled';
verifyEqual(tc, check_settings(S).continuum_test.nulls, {'pooled'});
S.continuum_test = rmfield(S.continuum_test, 'reps');
verifyError(tc, @() check_settings(S), 'check_settings:continuum_test');
S.continuum_test = tc.TestData.S.continuum_test;
S.continuum_test.n_null = 0;
verifyEqual(tc, check_settings(S).continuum_test.n_null, 0);
S.state_free = 'yes';
verifyError(tc, @() check_settings(S), 'check_settings:state_free');
S.state_free = false;
verifyFalse(tc, check_settings(S).state_free);
S.spectral_profile = 2;
verifyError(tc, @() check_settings(S), 'check_settings:spectral_profile');
verifyTrue(tc, check_settings(rmfield(S, 'spectral_profile')).spectral_profile);
end

function test_k_rule_setting(tc)
% S.k_rule: 'tolerance' (default) or 'null_excess', which needs the
% stability rule and the continuum test, and warns with fewer than 19 nulls
S = tc.TestData.S;
verifyEqual(tc, check_settings(S).k_rule, 'tolerance');
S.k_rule = 'NULL_EXCESS';
S.k_selection = 'stability';
S.continuum_test.n_null = 19;
verifyEqual(tc, verifyWarningFree(tc, @() check_settings(S)).k_rule, 'null_excess');
S.continuum_test.n_null = 4;
verifyWarning(tc, @() check_settings(S), 'check_settings:k_rule_nulls');
S.continuum_test.n_null = 0;
verifyError(tc, @() check_settings(S), 'check_settings:k_rule');
S.continuum_test.n_null = 19;
S.k_selection = 'median_vote';
verifyError(tc, @() check_settings(S), 'check_settings:k_rule');
S.k_selection = 'stability';
S.k_rule = 'largest';
verifyError(tc, @() check_settings(S), 'check_settings:k_rule');
% the run folder: the rule, and then the continuum test that chooses k
S0 = check_settings(tc.TestData.S);
V0 = states_settings(S0);
verifyFalse(tc, isfield(V0, 'k_rule') || isfield(V0, 'continuum_test'));
S0.k_rule = 'TOLERANCE';
verifyEqual(tc, states_settings(S0), V0);
S0.k_rule = 'NULL_EXCESS';
V1 = states_settings(S0);
verifyEqual(tc, V1.k_rule, 'null_excess');
verifyEqual(tc, V1.continuum_test, S0.continuum_test);
verifySubstring(tc, bns_run_dir(S0), '_k-null_excess_');
S0.continuum_test.n_null = 39;
verifyNotEqual(tc, bns_run_dir(S0), bns_run_dir(setfield(S0, 'continuum_test', V1.continuum_test))); %#ok<SFLD>
end

function test_equivalent_toolbox_versions(tc)
% a version listed under "equivalent" in toolbox_reference.json (a
% published version shown to give the same results as the validated one)
% is reported as 'equivalent', not as 'differs'
S = setup_toolboxes(tc.TestData.S);
R = toolbox_check(S);
fp = R.fingerprint(R.toolbox == "nbs");
ref = jsondecode(fileread(fullfile(S.root, 'toolbox_reference.json')));
ref.nbs = '0000000000000000';
ref.equivalent = struct('nbs', struct('fingerprint', char(fp), 'version', 'test', 'recorded', '2026-11-03'));
d = tempname;  mkdir(d);
c = onCleanup(@() rmdir(d, 's'));
fid = fopen(fullfile(d, 'toolbox_reference.json'), 'w');  fwrite(fid, jsonencode(ref));  fclose(fid);
T = S;  T.root = d;
R = toolbox_check(T);
verifyEqual(tc, R.status(R.toolbox == "nbs"), "equivalent");
ref.equivalent.nbs.fingerprint = '1111111111111111';
fid = fopen(fullfile(d, 'toolbox_reference.json'), 'w');  fwrite(fid, jsonencode(ref));  fclose(fid);
R = toolbox_check(T);
verifyEqual(tc, R.status(R.toolbox == "nbs"), "differs");
end

function test_defaults_and_workers(tc)
% An omitted field gets the template's value (the seed, and in a
% static-only run the static template's save_scouts and feature
% families); S.max_workers is capped at the computer's local cluster
S = tc.TestData.S;
S = rmfield(S, intersect(fieldnames(S), {'seed', 'save_scouts', 'static_families'}));
verifyEqual(tc, check_settings(S).seed, 20261015);
verifyEqual(tc, check_settings(setfield(S, 'static_matrices', {})).static_matrices, {'full'});   % the default
verifyEqual(tc, pipeline_settings().static_matrices, {'full'});   % the template's
S.dynamic = false;
C = check_settings(S);
verifyFalse(tc, C.save_scouts);
verifyEqual(tc, C.static_families, {'global', 'networks', 'regions', 'power'});
S.static_families = {'global'};
verifyEqual(tc, check_settings(S).static_families, {'global'});    % given: kept
S.max_workers = 100000;
C = check_settings(S);
if C.parallel && ~isempty(ver('parallel'))
    verifyEqual(tc, C.max_workers, parcluster('Processes').NumWorkers);
end
end

function test_groups_and_group_files(tc)
% numeric S.groups: a clear message instead of cellstr's error; S.group_files
% {} gives 'ctrl', 'psych' for any two groups (file names of stage 3 only)
% and valid names of the groups for more; explicit names must be valid
S = tc.TestData.S;
S.groups = [1 2];
verifyError(tc, @() check_settings(S), 'check_settings:groups');
try
    check_settings(S);
catch err
    verifySubstring(tc, err.message, '{''1'', ''2''}');
end
S.groups = {'1', '2'};
verifyEqual(tc, check_settings(S).group_files, {'ctrl', 'psych'});
S.groups = {'Healthy', 'First episode', '2nd'};
G = check_settings(S);
verifyEqual(tc, G.group_files, {'healthy', 'firstEpisode', 'x2nd'});
verifyEqual(tc, states_settings(S).group_files, G.group_files);      % the same run folder before and after the check
S.group_files = {'hc', 'fep', 'fep 2'};
verifyError(tc, @() check_settings(S), 'check_settings:groups');
S.group_files = {'hc', 'fep', 'fep'};
verifyError(tc, @() check_settings(S), 'check_settings:groups');
end

function test_categorical_covariates(tc)
% S.categorical_covariates: {} by default; its names must be covariates
S = tc.TestData.S;
verifyEqual(tc, check_settings(S).categorical_covariates, {});
S.covariates = {'age', 'site'};
S.categorical_covariates = 'site';
verifyEqual(tc, check_settings(S).categorical_covariates, {'site'});
S.categorical_covariates = {'site', 'scanner'};
verifyError(tc, @() check_settings(S), 'check_settings:categorical_covariates');
S.covariate_sets = struct('name', 'by scanner', 'correlations', 'x', 'covariates', {{'scanner'}}, 'columns', '');
verifyEqual(tc, check_settings(S).categorical_covariates, {'site', 'scanner'});   % a covariate of a set counts
end

function test_correlation_type(tc)
% S.correlation_type: 'pearson' by default, or 'spearman' (case ignored)
S = tc.TestData.S;
verifyEqual(tc, check_settings(S).correlation_type, 'pearson');
S.correlation_type = "Spearman";
verifyEqual(tc, check_settings(S).correlation_type, 'spearman');
for bad = {'kendall', 1, {'pearson'}}
    S.correlation_type = bad{1};
    verifyError(tc, @() check_settings(S), 'check_settings:correlation_type');
end
S = tc.TestData.S;                                      % S.correlation_test: 'wild_bootstrap' by default
verifyEqual(tc, check_settings(S).correlation_test, 'wild_bootstrap');
S = rmfield(S, 'correlation_test');
verifyEqual(tc, check_settings(S).correlation_test, 'wild_bootstrap');
S.correlation_test = 'Permutation';
verifyEqual(tc, check_settings(S).correlation_test, 'permutation');
S.correlation_test = 'bootstrap';
verifyError(tc, @() check_settings(S), 'check_settings:correlation_test');
S = tc.TestData.S;                                      % S.group_test: 'permutation' by default
verifyEqual(tc, check_settings(S).group_test, 'permutation');
S = rmfield(S, 'group_test');
verifyEqual(tc, check_settings(S).group_test, 'permutation');
S.group_test = "Sign_Flip";
verifyEqual(tc, check_settings(S).group_test, 'sign_flip');
S.group_test = 'flip';
verifyError(tc, @() check_settings(S), 'check_settings:group_test');
end

function test_signed_state_measure_warning_names_the_clustering(tc)
% a signed state measure: the warning says whether the clustering keeps the
% sign (kmeans_correlation) or not (modkmeans)
S = tc.TestData.S;
S.conn = unique([S.conn, {'aec_orth'}], 'stable');  S.state_conn = 'aec_orth';
verifyWarning(tc, @() check_settings(S), 'check_settings:signed');
txt = evalc('check_settings(S);');                    % every warning's text
verifySubstring(tc, txt, 'ignores the sign');
S.clustering = 'kmeans_correlation';
verifyWarning(tc, @() check_settings(S), 'check_settings:signed');
txt = evalc('check_settings(S);');
verifySubstring(tc, txt, 'keeps the sign');
verifyFalse(tc, contains(txt, 'ignores the sign'));
end

function test_dwpli_states_smoothing(tc)
% dwPLI states have their own smoothing threshold in their windows (60
% cycles, ten times those of wPLI; S.minTime's 5 windows would reject
% segments ten times longer): S.minTime_dwpli,
% default 0 (none), so their smoothed labels, the raw ones, are tested once;
% the run folders of the other measures do not change
S = tc.TestData.S;
S.conn = {'wpli', 'dwpli'};
V0 = states_settings(S);                                % wPLI states: S.minTime and S.minTime_s
verifyTrue(tc, isfield(V0, 'minTime') && isfield(V0, 'minTime_s') && ~isfield(V0, 'minTime_dwpli'));
S.state_conn = 'dwpli';
Q = verifyWarning(tc, @() check_settings(S), 'check_settings:smoothing');
verifyEqual(tc, Q.label_sets, {'raw'});
V = states_settings(S);                                 % dwPLI states: their threshold, not S.minTime's
verifyFalse(tc, isfield(V, 'minTime') || isfield(V, 'minTime_s'));
verifyEqual(tc, V.minTime_dwpli, 0);
verifyEqual(tc, states_settings(Q), V);                 % the same before and after check_settings
T = S;  T.minTime = 3;                                  % set, but not used with dwPLI states
verifyWarning(tc, @() check_settings(T), 'check_settings:not_used');
T = S;  T.state_conn = 'wpli';  T.minTime_dwpli = 2;    % set, but the states are of wPLI
verifyWarning(tc, @() check_settings(T), 'check_settings:not_used');
% no smoothing of the other measures' states either: tested once, as 'raw'
T = S;  T.state_conn = 'wpli';  T.minTime = 0;
Q = verifyWarning(tc, @() check_settings(T), 'check_settings:smoothing');
verifyEqual(tc, Q.label_sets, {'raw'});
T = S;  T.state_conn = 'wpli';  T.minTime_s = 0;
Q = verifyWarning(tc, @() check_settings(T), 'check_settings:smoothing');
verifyEqual(tc, Q.label_sets, {'raw'});
T = S;  T.state_conn = 'wpli';  T.minTime = 0;  T.minTime_s = 1;   % the seconds rule smooths
w = warning('off', 'all');  Q = check_settings(T);  warning(w);
verifyEqual(tc, Q.label_sets, {'raw', 'smoothed'});
T = S;  T.minTime_dwpli = -1;
verifyError(tc, @() check_settings(T), ?MException);
T = S;  T.minTime_dwpli = 2;                            % smoothed: both label sets, another run folder
ws = warning('off', 'all');
c = onCleanup(@() warning(ws));
verifyEqual(tc, check_settings(T).label_sets, {'raw', 'smoothed'});
verifyEqual(tc, states_settings(T).minTime_dwpli, 2);
verifyNotEqual(tc, bns_run_dir(check_settings(T)), bns_run_dir(check_settings(S)));
T = S;  T.label_sets = {'smoothed'};                    % asked for alone: kept
verifyEqual(tc, check_settings(T).label_sets, {'smoothed'});
end

function test_examples_are_valid(tc)
% every example of examples/ passes check_settings without a warning, with
% the states (S.dynamic)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'examples'));
cp = onCleanup(@() rmpath(fullfile(root, 'examples')));
d = dir(fullfile(root, 'examples', 'settings_*.m'));
verifyGreaterThanOrEqual(tc, numel(d), 6);
for i = 1:numel(d)
    [~, name] = fileparts(d(i).name);
    S = verifyWarningFree(tc, @() check_settings(feval(name)), name);
    verifyTrue(tc, S.dynamic, name);
end
end
