function tests = test_integration
%TEST_INTEGRATION The three stages on a varied dataset, end to end.
%   From the pipeline folder:  results = runtests('tests/test_integration.m')
%   The tests' eight recordings (example_recordings: recordings of the OpenNeuro example, or
%   simulated stand-ins when they are not there) are turned into a "foreign" dataset
%   in a temporary folder: a BIDS layout (sub-XX/eeg/ folders, found by a
%   pattern with subfolders), three file formats (BrainVision,
%   EDF with 'EEG Fp1-REF' labels and old 10-20 names, EEGLAB), two
%   sampling rates, missing channels, a rejected stretch (boundary event),
%   an epoched file, a flat channel; and a participants.tsv with other column names, text
%   groups, a text covariate and missing values. The pipeline runs with the
%   template 10-05 montage and reduced settings (few restarts and
%   permutations), the three stages by run_full_pipeline, and every stage
%   must produce its outputs; stage 4 again as features only
%   (S.statistical_analysis = false, next to it with S.analysis_name).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.root = root;
tc.TestData.tmp = tempname;
if ispc                                       % Windows: a path holds at most 259 characters and the
    root = getenv('RUNNER_TEMP');             % run's outputs lie up to ~200 below this folder: a short
    if isempty(root), root = tempdir; end     % one (on GitHub's runners, their own temporary folder)
    [~, name] = fileparts(tc.TestData.tmp);
    tc.TestData.tmp = fullfile(root, name(1:min(end, 10)));
end
mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
rmdir(tc.TestData.tmp, 's');
end

function test_foreign_dataset_end_to_end(tc)
S0 = setup_toolboxes(dev_settings());
data = fullfile(tc.TestData.tmp, 'data');
mkdir(data);
[src_dir, ~, src] = example_recordings(S0);
n_channels = zeros(1, numel(src));                             % expected in stage1_summary.csv
removed = [0 0 1 2];               % channels removed below, by mod(i, 4): epoched, BrainVision, EDF, EEGLAB
for i = 1:numel(src)
    f = fullfile(src_dir, src{i});
    hdr = ft_read_header(f);
    fs = hdr.Fs;
    dur = 40 * fs;
    dat = ft_read_data(f);
    dat = dat(:, 1:dur);
    n_channels(i) = hdr.nChans - removed(mod(i, 4) + 1) - (i == 5);   % sub-05: flat Pz
    name = sprintf('sub-%02d_task-rest_eeg', i);
    sd = fullfile(data, sprintf('sub-%02d', i), 'eeg');            % BIDS: one folder per subject
    mkdir(sd);
    switch mod(i, 4)
        case 1                                   % BrainVision, all channels (sub-05: Pz flat)
            if i == 5, dat(strcmp(hdr.label, 'Pz'), :) = 0; end
            ft_write_data(fullfile(sd, [name '.vhdr']), dat, 'header', hdr, 'dataformat', 'brainvision_eeg');
        case 2                                   % EDF, EDF-style labels, T3 instead of T7, no Oz
            h = hdr;
            h.label = strcat('EEG ', hdr.label, '-REF');
            h.label(strcmp(hdr.label, 'T7')) = {'EEG T3-REF'};
            keep = ~strcmp(hdr.label, 'Oz');
            h.label = h.label(keep);  h.nChans = nnz(keep);  h.chantype = repmat({'eeg'}, h.nChans, 1);
            h.chanunit = repmat({'uV'}, h.nChans, 1);
            ft_write_data(fullfile(sd, [name '.edf']), dat(keep, :), 'header', h, 'dataformat', 'edf');
        case 3                                   % EEGLAB at half the rate, boundary at 20 s, two channels removed
            EEG = load(f, '-mat');
            x = resample(double(EEG.data(:, 1:dur))', 1, 2)';
            keep = ~ismember({EEG.chanlocs.labels}, {'Fp1', 'AF4'});
            EEG.data = single(x(keep, :));  EEG.chanlocs = EEG.chanlocs(keep);  EEG.nbchan = nnz(keep);
            EEG.srate = fs / 2;  EEG.pnts = size(x, 2);  EEG.xmax = (EEG.pnts - 1) / EEG.srate;
            EEG.event = struct('type', 'boundary', 'latency', 20 * EEG.srate + 0.5, 'duration', 0, 'urevent', []);
            save(fullfile(sd, [name '.set']), '-struct', 'EEG', '-mat');
        case 0                                   % EEGLAB, epoched (4 x 10 s)
            EEG = load(f, '-mat');
            EEG.data = reshape(EEG.data(:, 1:dur), EEG.nbchan, 10 * fs, 4);
            EEG.pnts = 10 * fs;  EEG.trials = 4;  EEG.xmax = (EEG.pnts - 1) / fs;  EEG.event = [];
            save(fullfile(sd, [name '.set']), '-struct', 'EEG', '-mat');
    end
end
rng(1);
diagnosis = [repmat("control", 4, 1); repmat("patient", 4, 1)];
age = round(22 + 6 * rand(8, 1));
age(3) = NaN;                                                  % missing covariate
sex = ["F"; "M"; "M"; "F"; "M"; "F"; "M"; "F"];
cog_score = round(50 + 10 * randn(8, 1));
symptoms = [nan(4, 1); round(30 + 5 * randn(4, 1))];
P = table(compose("sub-%02d", (1:8)'), diagnosis, age, sex, cog_score, symptoms, 'VariableNames', ...
    {'participant_id', 'diagnosis', 'age', 'sex', 'cog_score', 'symptoms'});
writetable(P, fullfile(data, 'participants.tsv'), 'FileType', 'text', 'Delimiter', '\t');

% settings for this dataset: the template (pipeline_settings) and what differs
S = pipeline_settings();
S.data = data;
S.results = fullfile(tc.TestData.tmp, 'results');
S.file_pattern = {'sub-*/eeg/*.vhdr', 'sub-*/eeg/*.edf', 'sub-*/eeg/*.set'};
S.id_regexp = '^(sub-\d+)';
S.srate = [];  S.resample = 256;
S.core_duration = [];  S.min_segment = 4;
S.static_matrices = {'full', 'window_mean'};          % both (the default: the whole recording only)
S.montages = {'ASA_10-05_343'};
S.conn = {'plv', 'wpli', 'aec'};
S.bands = struct('name', {'beta1'}, 'fmin', {13}, 'fmax', {20});   % the band of the file names below
S.subs_info = fullfile(data, 'participants.tsv');
S.id_column = 'participant_id';  S.group_column = 'diagnosis';
S.groups = {'control', 'patient'};
S.NCs = 2:4;  S.reps = 5;  S.parallel = false;
S.stability = struct('splits', 3, 'reps', 3);
S.null_test = struct('n_surrogates', 2, 'reps', 3);
S.continuum_test = struct('n_null', 2, 'nulls', {{'recording', 'pooled'}}, 'n_windows', 2000, 'reps', 3, ...
    'splits', 3, 'stab_reps', 2);
S.n_perm = 200;  S.figures = true;  S.nbs.perms = 100;
S.label_sets = {'smoothed'};
S.comparisons = struct('name', 'patient - control', 'A', {{'diagnosis', '==', 'patient'}}, ...
    'B', {{'diagnosis', '==', 'control'}});
S.covariates = {'sex'};
S.correlations = struct('name', 'Cognition', 'columns', '^cog_', 'subjects', {{}}, ...
    'covariates', {{}}, 'zero_as_missing', false);
S.covariate_sets = struct('name', 'Cognition, age adjusted', 'correlations', 'Cognition', ...
    'covariates', {{'age'}}, 'columns', '^cog_');

S.psd.run = false;                                     % the PSD step: test_static_integration, test_psd
log = evalc('run_full_pipeline(S);');                 % the stages, one after the other
for k = [1 3 4]
    verifySubstring(tc, log, sprintf('Stage %d of 4: ', k));
end
verifySubstring(tc, log, 'Stage 2 of 4 (PSD analysis): skipped, S.psd.run = false');
verifySubstring(tc, log, 'stage1_summary.csv: 8 recordings, all made or reused');
verifySubstring(tc, log, 'k_criteria_*.csv');
Q = readtable(fullfile(S.results, 'Connectivity', 'stage1_summary.csv'), 'TextType', 'string');
verifyEqual(tc, height(Q), 8);
verifyEqual(tc, string(Q.status), repmat("ok", 8, 1), strjoin(string(Q.message), ' | '));
verifyEqual(tc, unique(Q.srate), 256);
verifyEqual(tc, Q.n_channels', n_channels);                   % sub-05: flat Pz left out
verifyEqual(tc, find(strlength(Q.flat_channels) > 0)', 5);
verifyEqual(tc, Q.flat_channels(5), "Pz");
verifyEqual(tc, Q.n_pieces', [1 1 2 4 1 1 2 4]);

res = fullfile(bns_run_dir(S), 'Results');
verifyTrue(tc, isfile(fullfile(res, 'CAT_IC_dyn_eloreta_beta1_wpli.mat')));
Ct = readtable(fullfile(res, 'continuum_test_eloreta_beta1_wpli.csv'), 'TextType', 'string');
verifyEqual(tc, sort(unique(Ct.null))', ["pooled", "recording"]);
for g = {'ctrl', 'psych'}
    verifyTrue(tc, isfile(fullfile(res, ['microfeatures_' g{1} '_eloreta_beta1_wpli.mat'])));
    verifyTrue(tc, isfile(fullfile(bns_run_dir(S), 'Results - smoothing', ['GT_metrics_' g{1} '_eloreta_beta1_wpli.mat'])));
end
Kc = readtable(fullfile(res, 'k_criteria_eloreta_beta1_wpli.csv'));        % k by stability
verifyTrue(tc, all(ismember({'stability', 'ari_p10', 'ari_p90', 'analysed'}, Kc.Properties.VariableNames)));
R = load(fullfile(res, 'CAT_IC_dyn_eloreta_beta1_wpli.mat'), 'results');
ik = find(Kc.analysed);                                                 % one k, the rule's (choose_k)
verifyEqual(tc, ik, choose_k(Kc.stability, Kc.K, S.k_alternatives));
verifyEqual(tc, size(R.results.kept_maps, 3), Kc.K_with_members(ik));
cover = accumarray(R.results.labels(:), 1);
verifyEqual(tc, cover, sort(cover, 'descend'));                         % states numbered by coverage
N = readtable(fullfile(res, 'null_test_eloreta_beta1_wpli.csv'), 'TextType', 'string');
verifyEqual(tc, N.criterion', ["mean_fit", "CH", "DB"]);
verifyEqual(tc, N.role', ["test", "descriptive", "descriptive"]);              % one criterion tested
verifyTrue(tc, N.p(1) >= 1/3 - 1e-9 && N.p(1) <= 1 && all(isnan(N.p(2:3))) && all(N.n_surrogates == 2));   % p >= 1/(n+1)
verifyEqual(tc, N.excess, N.real - N.surrogate_mean, 'AbsTol', 1e-4);         % CSV rounding
verifyEqual(tc, N.relative_excess(1), N.excess(1) / (1 - N.surrogate_mean(1)), 'RelTol', 1e-3);

out = fullfile(bns_run_dir(S), 'Analysis', 'Statistical analysis');
M = readtable(fullfile(out, 'summary.csv'), 'TextType', 'string');
verifyGreaterThanOrEqual(tc, height(M), 6);
verifyTrue(tc, all(M.group_tests > 0));
verifyTrue(tc, all(M.correlations > 0));
verifyTrue(tc, all(ismember(["spectral", "state_free"], M.family)));   % spectral profile, state-free features
verifyTrue(tc, isfile(fullfile(S.results, 'Connectivity', 'spectral_profile.csv')));
verifyTrue(tc, ismember("window_measures", M.family));               % power, frequency, artefacts of the windows
tg = fullfile(out, 'eloreta_beta1_wpli');
Wb = readtable(fullfile(tg, 'window_measures_by_state.csv'), 'TextType', 'string');
verifyEqual(tc, unique(Wb.state)', 1:size(R.results.maps, 3));
verifyTrue(tc, all(ismember(["power", "freq", "muscle", "eye"], Wb.measure)));
Wr = readtable(fullfile(tg, 'window_measures_by_state_regions.csv'), 'TextType', 'string');   % each region's power in each state
verifyEqual(tc, unique(Wr.state)', 1:size(R.results.maps, 3));
verifyTrue(tc, ismember("all", Wr.group) && numel(unique(Wr.region)) > 1);
verifyTrue(tc, isfile(fullfile(bns_run_dir(S), 'Analysis', 'Network visualization', 'eloreta_beta1_wpli', ...
    'state_region_power_eloreta_beta1_wpli.png')));
verifyTrue(tc, all(ismember("sequence_" + string(S.label_sets), M.family)));   % Markov and information features
Gs = readtable(fullfile(out, 'eloreta_beta1_wpli', ['sequence_' S.label_sets{1} '_group_comparison.csv']), 'TextType', 'string');
verifyFalse(tc, any(Gs.Parameter == "NonStationarity"));             % not tested (raw labels: computed, descriptive)
st = startsWith(M.family, ["microfeatures_", "GT_", "sequence_", "language_"]);   % the families of the states:
verifyTrue(tc, any(st) && all(startsWith(M.states_checks(st), ["passed", "failed: "])));   % stage 3's checks
verifyTrue(tc, all(ismissing(M.states_checks(~st)) | M.states_checks(~st) == ""));
verifyTrue(tc, isfile(fullfile(bns_run_dir(S), 'Results', 'states_checks_eloreta_beta1_wpli.csv')));
gf = default_group_files(S.groups);                                   % S.group_files is filled in by check_settings
Q = load(fullfile(bns_run_dir(S), 'Results', ['sequence_features_' gf{1} '_eloreta_beta1_wpli.mat']));
Q = Q.(['sequencefeatures_' gf{1}]);
verifyEqual(tc, numel(Q.Memory), numel(Q.ids));
verifyEqual(tc, numel(unique([Q.NWindows{:}])), 1);                 % one length for every recording
verifyEqual(tc, size(Q.DwellCoVRatio{1}), [1, size(R.results.maps, 3)]);
Gq = readtable(fullfile(tg, ['sequence_' S.label_sets{1} '_group_comparison.csv']), 'TextType', 'string');   % the family of S.label_sets
verifyTrue(tc, ismember("CoverageEntropy", Gq.Parameter));
v = [];                                                               % memory, irreversibility: NaN without df (2
for g = gf                                                            % states, or few switches: sequence_measures)
    D = load(fullfile(bns_run_dir(S), 'Results - smoothing', ['sequence_features_' g{1} '_eloreta_beta1_wpli.mat']));
    D = D.(['poulsen_temporal_smoothed_sequencefeatures_' g{1}]);
    v = [v; cell2mat(D.Memory(:)), cell2mat(D.Irreversibility(:))]; %#ok<AGROW>
end
tested = arrayfun(@(c) numel(unique(v(~isnan(v(:, c)), c))) > 1, 1:2);   % missing or constant for everyone:
verifyEqual(tc, ismember(["Memory", "Irreversibility"], Gq.Parameter), tested);   % left out (permu_ttest_permu_corr_BNS)
if size(R.results.maps, 3) == 2, verifyFalse(tc, any(~isnan(v(:)))); end
verifyTrue(tc, ismember("surrogate_variability", M.family));         % variability against stationary surrogates
Sv = readtable(fullfile(tg, 'surrogate_variability.csv'), 'TextType', 'string');
verifyTrue(tc, all(Sv.sd_conn_surrogate > 0));
verifyEqual(tc, Sv.sd_ratio, Sv.sd_conn ./ Sv.sd_conn_surrogate, 'RelTol', 1e-6);
Gv = readtable(fullfile(tg, 'surrogate_variability_group_comparison.csv'), 'TextType', 'string');
verifyTrue(tc, all(contains(Gv.StatisticalTest(Gv.Parameter == "sd_conn"), "sd_conn_surrogate")));
Sk = setup_toolboxes(S);                                              % the windows recomputed as stage 1 (S.versions enter the settings key)
[sv_subs, ~, ~, sv_files] = stage1_outputs(Sk, Sk.inv{1}, 'beta1');
Mc = load(sv_files{1}, 'cmats', 'info');
Sc = load(fullfile(S.results, 'Connectivity', 'Scouts time-series', sv_subs{1}, ...
    ['Scouts_' Sk.inv{1} '_' file_tag(Sk.montages{1}) '_' file_tag(Sk.atlases{1}) '.mat']));
[mw, fw] = window_mean_connectivity(double(Sc.src_data), Sc.srate, Mc.info.band_hz, Sc.segments, Sc.onset_s, Sk);
A = double(Mc.cmats{Sk.co});
A = reshape(A, size(A, 1), []);
verifyEqual(tc, fw, double(Mc.info.windows{Sk.co}.first_sample(:)));
verifyEqual(tc, mw, mean(A(:, tril(true(sqrt(size(A, 2))), -1)), 2), 'AbsTol', 1e-5);
verifyEqual(tc, Sv.mean_conn(1), mean(mw), 'AbsTol', 1e-5);
% S.k_rule = 'null_excess': stage 3 again in its own run folder (the
% clustering and its stability reused): the continuum test at every k before
% the choice; k_criteria gains its stability and the nulls'; the k analysed
% is the smallest above every null, or, when none is, the tolerance rule's
S3 = S;  S3.run_name = 'null_excess';  S3.k_rule = 'null_excess';
w3 = warning('off', 'check_settings:k_rule_nulls');
log3 = evalc('compute_modkmeans_states_meta_crit(S3);');
warning(w3);
res3 = fullfile(bns_run_dir(check_settings(S3)), 'Results');
K3 = readtable(fullfile(res3, 'k_criteria_eloreta_beta1_wpli.csv'));
verifyTrue(tc, all(ismember({'continuum_stability', 'null_stability_max', 'beats_nulls'}, K3.Properties.VariableNames)));
verifyEqual(tc, K3.stability, Kc.stability, 'AbsTol', 1e-12);              % the same stability (cached)
C3 = readtable(fullfile(res3, 'continuum_test_eloreta_beta1_wpli.csv'), 'TextType', 'string');
cs = C3(C3.measure == "stability", :);
verifyEqual(tc, unique(cs.k)', S.NCs);                                      % at every k
beats = arrayfun(@(k) all(cs.real(cs.k == k) > cs.null_max(cs.k == k)), K3.K);
verifyEqual(tc, logical(K3.beats_nulls), beats);
i3 = find(K3.analysed);
if any(beats)
    verifyEqual(tc, i3, find(beats, 1));
    verifySubstring(tc, log3, '(null_excess;');
else
    verifyEqual(tc, i3, choose_k(K3.stability, K3.K, S.k_alternatives));
    verifySubstring(tc, log3, 'none above the nulls: tolerance');
end
verifyEqual(tc, unique(C3.k(C3.measure == "bimodality")), K3.K(i3));      % the bimodality of the k analysed
Rl = readtable(fullfile(tg, 'reliability.csv'), 'TextType', 'string');   % split-half reliability
verifyEqual(tc, height(Rl), 3 * size(R.results.maps, 3) + 3);
for ls = S.label_sets                                                 % duration checks
    Du = readtable(fullfile(tg, ['durations_' ls{1} '.csv']), 'TextType', 'string');
    verifyEqual(tc, height(Du), size(R.results.maps, 3) * numel(S.comparisons));
end
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'tools'));
Tc = compare_runs(struct('S', S, 'band', 'beta1', 'name', 'a'), struct('S', S, 'band', 'beta1', 'name', 'b'), ...
    fullfile(S.results, 'compare_runs'));                             % a run against itself
verifyEqual(tc, Tc.windows.ari_time, 1, 'AbsTol', 1e-12);
verifyEqual(tc, Tc.windows.ari_backfit_A_maps, 1, 'AbsTol', 1e-12);
verifyEqual(tc, Tc.maps.r_dev, ones(height(Tc.maps), 1), 'AbsTol', 1e-9);
C = readtable(fullfile(out, 'eloreta_beta1_wpli', 'GT_smoothed_correlations.csv'), 'TextType', 'string');
verifyEqual(tc, sort(unique(C.CorrelationSet))', ["Cognition", "Cognition, age adjusted"]);
verifyTrue(tc, all(ismember({'p_maxT_family', 'family_p', 'family_q', 'family_selected', 'p_bb', 'significant'}, ...
    C.Properties.VariableNames)));
Fm = readtable(fullfile(out, 'families.csv'), 'TextType', 'string');   % every family of the run, with F and R
verifyEqual(tc, unique(Fm.F), nnz(~isnan(Fm.family_p)));
verifyEqual(tc, unique(Fm.family_test), "max-statistic");
verifyGreaterThanOrEqual(tc, height(Fm), 2 * height(M));             % comparisons and correlation sets of each family
nF = regexp(log, 'Permutation\s+resolution:\s+(\d+)\s+families\s+\(at\s+most,\s+counted', 'tokens', 'once');   % counted before
verifyNotEmpty(tc, nF);
verifyGreaterThanOrEqual(tc, str2double(nF{1}), height(Fm));
nbs_file = fullfile(bns_run_dir(S), 'Analysis', 'NBS', 'eloreta_beta1_wpli', 'NBS_full.csv');
verifyTrue(tc, isfile(nbs_file));
Nb = readtable(nbs_file, 'TextType', 'string');
if height(Nb)                                  % p = (b + 1) / (perms + 1): never 0
    verifyTrue(tc, all(Nb.p >= 1 / 101 - 1e-9) && all(abs(Nb.p * 101 - round(Nb.p * 101)) < 1e-3));
end

% features only (S.statistical_analysis = false), next to the statistics
% (S.analysis_name): every family's features and the descriptive outputs,
% no test; the features are those the tests used (a group's mean)
Sf = S;  Sf.statistical_analysis = false;  Sf.analysis_name = 'features';
logf = evalc('run_full_pipeline(Sf, ''from'', 4);');
af = analysis_dir(Sf);
outf = fullfile(af, 'Statistical analysis');
tgf = fullfile(outf, 'eloreta_beta1_wpli');
verifyFalse(tc, contains(logf, 'Done with errors') || contains(logf, 'FAILURE'), logf);   % (the checks of
verifyFalse(tc, isfile(fullfile(outf, 'failures.csv')));                     % the states may fail: a warning)
verifySubstring(tc, logf, '(features only)');
verifyFalse(tc, contains(logf, 'Permutation resolution'));
verifyFalse(tc, contains(logf, 'tested and adjusted anyway'));                % nothing tested
Mf = readtable(fullfile(outf, 'summary.csv'), 'TextType', 'string', 'Delimiter', ',');
if any(startsWith(Mf.states_checks, "failed"))
    verifySubstring(tc, logf, 'have their features written anyway');
end
verifyEqual(tc, sort(Mf.tag + "|" + Mf.family), sort(M.tag + "|" + M.family));   % the same families
verifyEqual(tc, unique(Mf.status), "features only");
verifyTrue(tc, all(startsWith(Mf.states_checks(startsWith(Mf.family, ["microfeatures_", "GT_", "sequence_"])), ...
    ["passed", "failed: "])));
for fam = ["microfeatures_", "GT_", "sequence_"] + S.label_sets{1}
    verifyTrue(tc, isfile(fullfile(tgf, "features_" + fam + ".csv")), fam);
end
for fam = ["state_free", "window_measures", "surrogate_variability"]
    verifyTrue(tc, isfile(fullfile(tgf, "features_" + fam + ".csv")), fam);
end
verifyTrue(tc, isfile(fullfile(tgf, 'features_full.csv')) && isfile(fullfile(tgf, 'features_window_mean.csv')));
verifyTrue(tc, isfile(fullfile(outf, 'spectral_profile', 'features_spectral.csv')));
verifyEmpty(tc, [dir(fullfile(outf, '**', '*_group_comparison.*')); dir(fullfile(outf, '**', '*_correlations.*'))]);
verifyFalse(tc, isfile(fullfile(outf, 'families.csv')));
verifyFalse(tc, isfolder(fullfile(af, 'NBS')));
verifyEmpty(tc, dir(fullfile(tgf, 'durations_*.csv')));                  % duration checks: tests
verifyEmpty(tc, dir(fullfile(af, '**', 'state_network_contrast_*.csv')));   % state network contrast: a test
for f = {'reliability.csv', 'state_pieces.csv', 'state_free_features.csv', 'window_measures_by_state.csv', ...
        'surrogate_variability.csv'}                                     % descriptive: the main run's values
    A = readtable(fullfile(tg, f{1}), 'TextType', 'string', 'Delimiter', ',');
    B = readtable(fullfile(tgf, f{1}), 'TextType', 'string', 'Delimiter', ',');
    verifyEqual(tc, B, A, f{1});
end
verifyTrue(tc, isfile(fullfile(af, 'Network visualization', 'eloreta_beta1_wpli', ...
    'state_region_power_eloreta_beta1_wpli.png')));
Gm = readtable(fullfile(tg, ['GT_' S.label_sets{1} '_group_comparison.csv']), 'TextType', 'string', 'Delimiter', ',');
Ff = readtable(fullfile(tgf, ['features_GT_' S.label_sets{1} '.csv']), 'TextType', 'string', 'Delimiter', ',');
g = Gm(find(Gm.Comparison == "patient - control" & ~isnan(Gm.mean_A), 1), :);
x = Ff(Ff.feature == g.Parameter & Ff.state == g.state & ~isnan(Ff.value), :);
[~, r] = ismember(x.id, P.participant_id);
a = x.value(P.diagnosis(r) == "patient");
verifyEqual(tc, [mean(a), numel(a)], [g.mean_A, g.N_A], 'AbsTol', 1e-9);

% the surrogate values are cached per recording (results/Connectivity/
% surrogate_variability/<tag>/): stage 4 again reads them (the same values,
% none computed; a value planted in the cache comes back), and another
% number of surrogates computes them all again
cdir = fullfile(S.results, 'Connectivity', 'surrogate_variability', 'eloreta_beta1_wpli');
cf = dir(fullfile(cdir, '*.mat'));
verifyEqual(tc, numel(cf), height(Sv));
sv_csv = fullfile(tg, 'surrogate_variability.csv');
txt = evalc('surrogate_variability(Sk, Sk.inv{1}, ''beta1'', ''eloreta_beta1_wpli'');');
verifySubstring(tc, txt, sprintf('Surrogate variability: %d recordings, 0 to compute', height(Sv)));
Sv2 = readtable(sv_csv, 'TextType', 'string');
verifyEqual(tc, Sv2(:, 2:end), Sv(:, 2:end));
w = load(fullfile(cdir, cf(1).name));
w.r.sd_conn_surrogate = 7;
save(fullfile(cdir, cf(1).name), '-struct', 'w');
evalc('surrogate_variability(Sk, Sk.inv{1}, ''beta1'', ''eloreta_beta1_wpli'');');
verifyEqual(tc, nnz(readtable(sv_csv).sd_conn_surrogate == 7), 1);
Sk2 = Sk;  Sk2.surrogate_variability_n = 2;
txt = evalc('surrogate_variability(Sk2, Sk2.inv{1}, ''beta1'', ''eloreta_beta1_wpli'');');
verifySubstring(tc, txt, sprintf('%d recordings, %d to compute', height(Sv), height(Sv)));
verifyFalse(tc, any(readtable(sv_csv).sd_conn_surrogate == 7));

% a file left by an earlier run (energy-entropy, off in this run) is removed
% by stage 3, so stage 4 cannot read it
stale = fullfile(bns_run_dir(S), 'Results', 'signal_energy_entropy_eloreta_beta1_wpli.mat');
x = 1; save(stale, 'x');
compute_modkmeans_states_meta_crit(S);
verifyFalse(tc, isfile(stale));
verifyTrue(tc, isfile(fullfile(bns_run_dir(S), 'Results', 'CAT_IC_dyn_eloreta_beta1_wpli.mat')));

% the alternative clustering method (stage 3): its own run folder, signed states
S.clustering = 'kmeans_correlation';  S.null_test.n_surrogates = 0;
compute_modkmeans_states_meta_crit(S);
verifyTrue(tc, startsWith(string(fileparts(fullfile(bns_run_dir(S), 'x'))), ...
    string(fullfile(S.results, 'Connectivity', 'BNS analysis', 'kmeans_correlation_2_4_'))));
R = load(fullfile(bns_run_dir(S), 'Results', 'CAT_IC_dyn_eloreta_beta1_wpli.mat'), 'results');
verifyEqual(tc, R.results.clustering, 'kmeans_correlation');
verifyTrue(tc, isnan(R.results.anticorrelated_windows));
verifyTrue(tc, all(isnan(R.results.anticorrelated_by_state)));
verifyTrue(tc, isfile(fullfile(bns_run_dir(S), 'Results - smoothing', 'microfeatures_psych_eloreta_beta1_wpli.mat')));

% state matrices pooled over all the samples of each state's windows
% (S.state_matrix = 'pooled'): their own run folder, the same states and
% labels; the Mean* graph features are those of the pooled matrices (lower:
% the short-window bias removed), their SDs those of the windows
d0 = bns_run_dir(S);
S.state_matrix = 'pooled';
txt = evalc('compute_modkmeans_states_meta_crit(S);');
verifySubstring(tc, txt, 'State matrices pooled over each state''s windows');
d1 = bns_run_dir(S);
verifyNotEqual(tc, d1, d0);
for sub = {'Results', 'Results - smoothing'}
    f0 = dir(fullfile(d0, sub{1}, 'GT_metrics_*_eloreta_beta1_wpli.mat'));
    verifyNotEmpty(tc, f0);
    for i = 1:numel(f0)
        a = struct2cell(load(fullfile(d0, sub{1}, f0(i).name)));  a = a{1};
        b = struct2cell(load(fullfile(d1, sub{1}, f0(i).name)));  b = b{1};
        verifyEqual(tc, b.MSClass, a.MSClass);
        verifyEqual(tc, b.StrengthStdDev, a.StrengthStdDev);
        verifyEqual(tc, b.CPLCoeffVar, a.CPLCoeffVar);
        verifyLessThan(tc, mean([b.MeanStrength{:}], 'omitnan'), mean([a.MeanStrength{:}], 'omitnan'));
    end
end
end
