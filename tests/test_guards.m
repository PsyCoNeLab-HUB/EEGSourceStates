function tests = test_guards
%TEST_GUARDS Stops and warnings of stage 1, the PSD analysis, the subject table and the statistics.
%   From the pipeline folder:  results = runtests('tests/test_guards.m')
%   Each test makes the situation a stop or a warning is there for and
%   checks that it is raised (its identifier and what its message names):
%   - the subject table: a tab-separated .tsv with decimal commas read
%     correctly; numbers read as missing values give a warning;
%   - stage 1: an output without its recording's summary (info.qc: the run
%     stopped after saving it) is computed again, not skipped; eLORETA's
%     convergence read from FieldTrip's lines (the same as the iteration of
%     mkfilt_eloreta done again here) and written in stage1_summary.csv, and
%     a warning when it had not converged;
%   - the PSD analysis: little data inside the Welch segments, a share of
%     the data used or of poor specparam fits that differs between the
%     groups, a fit range above 0.35 x the sampling rate;
%   - the statistics: negative edges of an amplitude correlation;
%   - setup_toolboxes: a toolbox without a licence; Brainstorm's own
%     process_fooof before FieldTrip's copy on the path.
%   Stage 1 runs once, on two recordings of static_test_recordings (static
%   only, eLORETA, wPLI and orthogonalised AEC); the PSD analysis on ten
%   recordings simulated here (100 Hz, sensor level). Warnings that the code
%   gives in the middle of a run are turned into errors for the test
%   (stopped_by_warning), so that the run stops there: the rest of the run
%   is not needed to see them.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'simulation'));
addpath(stage_folder(root, 'PSD analysis'));
S = static_test_settings();
S.parallel = false;
S.conn = {'wpli', 'aec_orth'};
S = setup_toolboxes(S);
all_data = static_test_recordings(S);
tmp = tempname;
mkdir(tmp);
tc.TestData.tmp = tmp;                              % (teardownOnce removes it, also when setupOnce stops)
S.data = fullfile(tmp, 'data');
for id = {'sub-control01', 'sub-patient01'}
    mkdir(fullfile(S.data, id{1}));
    copyfile(fullfile(all_data, id{1}), fullfile(S.data, id{1}));
end
copyfile(fullfile(all_data, 'participants.tsv'), S.data);
S.file_pattern = {'sub-*/eeg/*_eeg.set', 'sub-*/eeg/*_eeg.edf'};   % the patient's recording is in EDF
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(S.data, 'participants.tsv');
S.id_column = 'participant_id';
S.results = fullfile(tmp, 'stage1');
evalc('run_all(S);');
tc.TestData.S = S;
tc.TestData.root = root;
tc.TestData.psd_data = psd_recordings(S, fullfile(tmp, 'psd_data'));
end

function teardownOnce(tc)
if isfield(tc.TestData, 'tmp') && isfolder(tc.TestData.tmp), rmdir(tc.TestData.tmp, 's'); end
end

%% Helpers
function quiet(f)
% f() with its printed output hidden
evalc('f()');
end

function err = stopped_by_warning(id, f)
% f() with the warning id turned into an error, so that f stops where it
% gives that warning: the error (identifier id, the warning's message), or
% an error 'test_guards:none' when f ran to its end without that warning
s = warning('query', id);
warning('error', id);
c = onCleanup(@() warning(s.state, id));
err = MException('test_guards:none', 'no warning %s', id);
try
    f();
catch err
end
end

function Q = summary(results)
Q = readtable(fullfile(results, 'Connectivity', 'stage1_summary.csv'), 'TextType', 'string');
end

function f = static_file(results, rec)
% the static output of one recording (eLORETA, alpha) of the stage 1 run
d = dir(fullfile(results, 'Connectivity', 'cmats', rec, 'static_cmats_eloreta_*_alpha.mat'));
assert(isscalar(d), 'one static output of %s expected', rec);
f = fullfile(d.folder, d.name);
end

function folder = psd_recordings(S, folder)
% 5 controls and 5 patients at 100 Hz on the 64 channels of
% sim.static_params: independent 1/f^2 noise on every channel, 60 s for the
% controls and 61 s for the patients (so the share of their seconds inside
% the Welch segments differs); the patients' channels also carry sines at
% seven frequencies, with a phase of their own on each channel (they are
% not removed by the average reference): more peaks than specparam fits
% (3), so most of their fits have R^2 below 0.9
p = sim.static_params(S);
fs = 100;
rs = RandStream('mrg32k3a', 'Seed', 3);
nc = numel(p.channels);
ids = strings(10, 1);  grp = strings(10, 1);
for k = 1:10
    patient = k > 5;
    grp(k) = "control";
    if patient, grp(k) = "patient"; end
    ids(k) = sprintf('sub-%s%02d', grp(k), mod(k - 1, 5) + 1);
    n = (60 + patient) * fs;
    X = brown_noise(nc, n, fs, rs);
    if patient
        t = (0:n - 1) / fs;
        for hz = [5 9 14 19 24 29 34]
            X = X + 3 * sin(2 * pi * hz * t + 2 * pi * rand(rs, nc, 1));
        end
    end
    sim.write_eeg(fullfile(folder, char(ids(k)), 'eeg', char(ids(k) + "_task-rest_eeg")), 10 * X, fs, p.channels, 'set');
end
writetable(table(ids, grp, 'VariableNames', {'participant_id', 'group'}), fullfile(folder, 'participants.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');
end

function x = brown_noise(n_sig, n, fs, rs)
% independent noise of power 1/f^2 (above 0.5 Hz), unit RMS per row
nf = 2 ^ nextpow2(n);
f = (0:nf / 2)' / nf * fs;
amp = zeros(size(f));
amp(f >= 0.5) = 1 ./ f(f >= 0.5);
X = (randn(rs, nf / 2 + 1, n_sig) + 1i * randn(rs, nf / 2 + 1, n_sig)) .* amp;
X(1, :) = 0;
X(end, :) = real(X(end, :));
x = ifft([X; conj(X(end - 1:-1:2, :))], 'symmetric');
x = x(1:n, :).';
x = x ./ std(x, 0, 2);
end

function S = psd_settings(tc, run_name)
% the PSD analysis of psd_recordings: sensor level, relative alpha power,
% no tests (spectra and measures only), in a folder of its own (run_name);
% the spectra are computed once and reused by the other tests
S = tc.TestData.S;
S.data = tc.TestData.psd_data;
S.file_pattern = {'sub-*/eeg/*_eeg.set'};
S.subs_info = fullfile(S.data, 'participants.tsv');
S.results = fullfile(tc.TestData.tmp, 'psd');
S.run_name = run_name;
S.psd.levels = {'sensor'};
S.psd.measures = {'relative'};
S.psd.bands = struct('name', 'alpha', 'fmin', 7, 'fmax', 13);
S.psd.cluster.run = false;
S.psd.vertex_maps = false;
S.comparisons = S.comparisons([]);
S.correlations = S.correlations([]);
S.figures = false;
end

%% The subject table
function test_tab_separated_table_with_decimal_commas(tc)
% a tab-separated table (.tsv) exported by Excel with European settings:
% the tab is its delimiter, and "286,5" in a column that also holds "400"
% is read as 286.5 (with a decimal point it would be missing, silently);
% every value is read, so no warning
S = tc.TestData.S;
S.data = '';
f = fullfile(tc.TestData.tmp, 'decimal_comma.tsv');
fid = fopen(f, 'w');
fprintf(fid, 'ID\tgroup\tage\tCPZ_equival\nCASE_001\tSZ\t23,5\t286,5\nCASE_002\tSZ\t21\t400\nCTRL_001\tHC\t30,25\t\n');
fclose(fid);
S.subs_info = f;  S.id_column = 'ID';
T = verifyWarningFree(tc, @() read_subject_table(S));
verifyEqual(tc, T.Properties.VariableNames, {'ID', 'group', 'age', 'CPZ_equival'});
verifyEqual(tc, T.ID, ["CASE_001"; "CASE_002"; "CTRL_001"]);
verifyEqual(tc, T.age, [23.5; 21; 30.25]);
verifyEqual(tc, T.CPZ_equival, [286.5; 400; NaN]);
end

function test_numbers_read_as_missing_give_a_warning(tc)
% a value with digits that is not a number ("12 years") in a numeric
% column that is not a covariate (a covariate stops the run instead): it
% is read as missing, and a warning names the column and the value, since
% every test would leave that subject out of the column silently
S = tc.TestData.S;
S.data = '';
f = fullfile(tc.TestData.tmp, 'lost_values.csv');
score = string(10 + (1:10)');
score(4) = "12 years";
writetable(table("P" + (1:10)', repmat("SZ", 10, 1), score, 'VariableNames', {'ID', 'group', 'score'}), f);
S.subs_info = f;  S.id_column = 'ID';
lastwarn('');
T = [];
evalc('T = read_subject_table(S);');
[msg, id] = lastwarn();
verifyEqual(tc, id, 'read_subject_table:lost_values');
verifySubstring(tc, msg, 'score: 1 ("12 years")');
verifyTrue(tc, isnumeric(T.score));
verifyTrue(tc, isnan(T.score(4)));
verifyEqual(tc, T.score([1:3, 5:10]), 10 + [1:3, 5:10]');
end

%% Stage 1
function test_output_without_its_summary_is_computed_again(tc)
% stage 1 adds the summary of a recording (info.qc) to its outputs once
% every band is saved: an output without it, left by a run that stopped
% after saving it, is computed again by the next run, not skipped as up to
% date; the other recording is skipped
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'unfinished');
copyfile(tc.TestData.S.results, S.results);
f = static_file(S.results, 'sub-patient01_task-rest_eeg');
w = load(f, 'info');
info = rmfield(w.info, 'qc'); %#ok<NASGU>
save(f, 'info', '-append');
evalc('run_all(S);');
Q = summary(S.results);
verifyEqual(tc, Q.status(contains(Q.file, "sub-patient01")), "ok");
verifyEqual(tc, Q.status(contains(Q.file, "sub-control01")), "skipped (up to date)");
w = load(f, 'info');
verifyTrue(tc, isfield(w.info, 'qc'));
end

function test_eloreta_convergence_read_from_fieldtrip(tc)
% get_inverse_solution reads eLORETA's number of iterations and the last
% relative change of its weights from the lines FieldTrip's mkfilt_eloreta
% prints: they must equal those of the same iteration done again here (one
% orientation per source, so the weights are numbers; FieldTrip stops after
% 21 iterations or below a change of 1e-6), on 200 sources of the 61-channel
% cap. No convergence warning for them; stage 1 writes both values in
% stage1_summary.csv
S = tc.TestData.S;
[~, lf] = get_ftHeadmodel_and_ftLeadfield('EEGLAB_61', 'Desikan_Killiany_68', S);
el = get_ftElec('EEGLAB_61');
C = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'tess_cortex_pial_low.mat'), 'VertNormals');
n = numel(lf.leadfield);
v = round(linspace(1, n, 200));
lf.leadfield = lf.leadfield(v);
lf.pos = lf.pos(v, :);
if isfield(lf, 'inside'), lf.inside = lf.inside(v); end
N = C.VertNormals(v, :);
G = zeros(61, numel(v));
for i = 1:numel(v)
    G(:, i) = lf.leadfield{i} * N(i, :)';
end
rng(3);
X = randn(61, 2000);
lastwarn('');
conv = [];
evalc('[~, conv] = get_inverse_solution(X, 256, eye(61), [], lf, el, N, {''eloreta''}, struct(''eloreta_lambda'', 0.05));');
[~, id] = lastwarn();
verifyNotEqual(tc, id, 'get_inverse_solution:eloreta_convergence');
r = eloreta_changes(G, 0.05);
verifyEqual(tc, conv.eloreta_iterations, numel(r));
verifyEqual(tc, conv.eloreta_reldef, r(end), 'RelTol', 1e-3);   % printed with 5 significant digits
verifyLessThan(tc, conv.eloreta_reldef, 1e-4);
Q = summary(S.results);
verifyTrue(tc, all(Q.eloreta_iterations >= 2 & Q.eloreta_iterations <= 21));
verifyTrue(tc, all(Q.eloreta_reldef > 0 & Q.eloreta_reldef < 1e-4));
end

function r = eloreta_changes(G, lambda)
% the relative changes of the weights at each iteration of FieldTrip's
% mkfilt_eloreta (inverse/private), for sources of one orientation (G:
% channels x sources): weights w = sqrt(g' M g), M = (G W^-1 G' + alpha I)^-1,
% alpha = lambda x trace(G W^-1 G') / channels
[nc, ns] = size(G);
w = ones(1, ns);
r = zeros(1, 0);
for k = 1:21
    winv = 1 ./ (w + w / 1e6);
    K = G * (winv(:) .* G');
    M = inv(K + lambda * trace(K) / nc * eye(nc));
    old = w;
    m = sum(G .* (M * G), 1);
    w = sqrt(m + m / 1e10);
    r(end + 1) = norm(w - old) / norm(old); %#ok<AGROW>
    if r(end) < 1e-6, break; end
end
end

function test_eloreta_not_converged_gives_a_warning(tc)
% a last relative change of eLORETA's weights above 1e-4 gives a warning
% naming it. FieldTrip's eLORETA halves the change at every iteration, so
% that a real leadfield ends near 2e-6 after its 21: here
% ft_sourceanalysis is replaced, for this test only, by a stand-in that
% prints the changes of a run that had not converged (0.7^k) and returns
% filters of zeros
S = tc.TestData.S;
d = fullfile(tc.TestData.tmp, 'standin');
mkdir(d);
writelines(["function source = ft_sourceanalysis(cfg, data)"
    "% stand-in for a test: the lines of an eLORETA run that had not converged"
    "for k = 1:21"
    "    disp(0.7 ^ k)"
    "end"
    "source.avg.filter = repmat({zeros(1, numel(data.label))}, numel(cfg.sourcemodel.leadfield), 1);"
    "end"], fullfile(d, 'ft_sourceanalysis.m'));
addpath(d);
c = onCleanup(@() remove_standin(d));
[~, lf] = get_ftHeadmodel_and_ftLeadfield('EEGLAB_61', 'Desikan_Killiany_68', S);
el = get_ftElec('EEGLAB_61');
C = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'tess_cortex_pial_low.mat'), 'VertNormals');
X = randn(61, 500);
[F, conv] = verifyWarning(tc, @() get_inverse_solution(X, 256, eye(61), [], lf, el, C.VertNormals, {'eloreta'}), ...
    'get_inverse_solution:eloreta_convergence');
verifyEqual(tc, conv.eloreta_iterations, 21);
verifyEqual(tc, conv.eloreta_reldef, 0.7 ^ 21, 'RelTol', 1e-3);
verifyEqual(tc, size(F), [1, numel(lf.leadfield), 61]);
err = stopped_by_warning('get_inverse_solution:eloreta_convergence', ...
    @() get_inverse_solution(X, 256, eye(61), [], lf, el, C.VertNormals, {'eloreta'}));
verifySubstring(tc, err.message, 'had not converged after 21 iterations');
end

function remove_standin(d)
rmpath(d);
clear('ft_sourceanalysis');
end

%% The PSD analysis
function test_psd_little_data_in_the_segments_gives_a_warning(tc)
% recordings with fewer than 30 Welch segments (here 4-s segments with 50%
% overlap of about 60 s: 28 or 29) give a warning naming them
S = psd_settings(tc, 'data_used');
err = stopped_by_warning('psd:data_used', @() quiet(@() run_psd_analysis(S)));
verifyEqual(tc, err.identifier, 'psd:data_used');
verifySubstring(tc, err.message, '10 recording(s)');
verifySubstring(tc, err.message, 'sub-patient05_task-rest_eeg');
end

function test_psd_data_used_differing_between_groups(tc)
% the share of each recording's seconds inside the Welch segments differs
% between the groups (60 s against 61 s: the last second of the patients
% fits no segment): a warning with the groups' medians
S = psd_settings(tc, 'data_used_groups');
err = stopped_by_warning('psd:data_used_groups', @() quiet(@() run_psd_analysis(S)));
verifyEqual(tc, err.identifier, 'psd:data_used_groups');
verifySubstring(tc, err.message, 'control and patient differ in the share of the analysed seconds');
end

function test_psd_fit_quality_differing_between_groups(tc)
% the share of channels whose specparam fit has R^2 below 0.9 differs
% between the groups (the patients' spectra have more peaks than the fit
% takes): a warning, since their exponent, offset and periodic power are
% tested whatever the fit
S = psd_settings(tc, 'fit_groups');
err = stopped_by_warning('psd:fit_groups', @() quiet(@() run_psd_analysis(S)));
verifyEqual(tc, err.identifier, 'psd:fit_groups');
verifySubstring(tc, err.message, 'sensor: control and patient differ in the share of its channels');
end

function test_psd_fit_range_above_the_sampling_rate(tc)
% S.psd.fit_range reaching 40 Hz with recordings at 100 Hz (above 0.35 x
% the rate, where the anti-alias filter bends the spectrum): a warning
% naming the recordings and their rate
S = psd_settings(tc, 'fit_range');
err = stopped_by_warning('psd:fit_range_rate', @() quiet(@() run_psd_analysis(S)));
verifyEqual(tc, err.identifier, 'psd:fit_range_rate');
verifySubstring(tc, err.message, '10 recording(s)');
verifySubstring(tc, err.message, '(100 Hz)');
end

%% The statistics
function test_negative_edges_give_a_warning(tc)
% an amplitude correlation (orthogonalised AEC) with more than 5% of its
% edges negative in the median recording: its graph metrics and region
% strengths use the positive part, which grows with the noise, so the
% static analyses warn (here every edge is made negative in the outputs of
% stage 1)
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'negative');
copyfile(tc.TestData.S.results, S.results);
for rec = {'sub-control01_task-rest_eeg', 'sub-patient01_task-rest_eeg'}
    f = static_file(S.results, rec{1});
    w = load(f, 'static_full_cmats', 'info');
    k = strcmp(w.info.conn, 'aec_orth');
    static_full_cmats = w.static_full_cmats;
    static_full_cmats(k, :, :) = -abs(static_full_cmats(k, :, :)) - 0.01; %#ok<NASGU>
    save(f, 'static_full_cmats', '-append');
end
S.static_measures = {'aec_orth'};
S.static_families = {'global'};
adir = fullfile(tc.TestData.tmp, 'negative_analysis');
err = stopped_by_warning('static_analysis:negative_edges', @() quiet(@() static_analysis(S, 'eloreta', 'alpha', adir)));
verifyEqual(tc, err.identifier, 'static_analysis:negative_edges');
verifySubstring(tc, err.message, 'eloreta_alpha_aec_orth, full matrix: 100% of the edges are negative');
end

%% Toolboxes
function test_missing_licence_gives_a_warning(tc)
% the Signal Processing Toolbox without a licence (license('test', ...)
% false: a function license on the path for this test only, that says so
% for it and asks MATLAB's own for anything else): setup_toolboxes warns,
% naming it, before a stage would stop at its first call
d = fullfile(tc.TestData.tmp, 'no_licence');
mkdir(d);
writelines(["function varargout = license(varargin)"
    "% stand-in for a test: no licence of the Signal Processing Toolbox"
    "if nargin == 2 && strcmpi(varargin{1}, 'test') && strcmpi(varargin{2}, 'Signal_Toolbox')"
    "    varargout{1} = 0;                  % as MATLAB's license('test', ...): a double"
    "    return"
    "end"
    "[varargout{1:max(nargout, 1)}] = builtin('license', varargin{:});"
    "end"], fullfile(d, 'license.m'));
ws = warning('off', 'MATLAB:dispatcher:nameConflict');     % (a function named as a MATLAB built-in)
addpath(d);
c = onCleanup(@() remove_licence(d, ws));
S = static_test_settings();
S.parallel = false;
err = stopped_by_warning('setup_toolboxes:licence', @() quiet(@() setup_toolboxes(S)));
verifyEqual(tc, err.identifier, 'setup_toolboxes:licence');
verifySubstring(tc, err.message, 'No licence found for the Signal Processing Toolbox');
verifyFalse(tc, contains(err.message, 'Statistics'));
end

function remove_licence(d, ws)
rmpath(d);
clear('license');
warning(ws);
end

function test_brainstorm_specparam_first_on_the_path_stops(tc)
% Brainstorm's whole folder on the path, as when Brainstorm was started in
% the session: its own process_fooof (a stand-in, in Brainstorm's folder
% layout) comes before FieldTrip's copy. setup_toolboxes stops when the run
% fits specparam (the PSD analysis), naming the copy found and the folder to
% take off the path, and goes on when the run makes no such fit
bst = fullfile(tc.TestData.tmp, 'standin', 'brainstorm3');
d = fullfile(bst, 'toolbox', 'process', 'functions');
mkdir(d);
writelines(["function varargout = process_fooof(varargin) %#ok<STOUT>"
    "% stand-in for a test: Brainstorm's own copy, first on the path"
    "error('test_guards:standin', 'stand-in of Brainstorm''s process_fooof');"
    "end"], fullfile(d, 'process_fooof.m'));
addpath(d);
c = onCleanup(@() remove_standin_fooof(d));
found = which('process_fooof');
verifyTrue(tc, endsWith(found, fullfile('standin', 'brainstorm3', 'toolbox', 'process', 'functions', ...
    'process_fooof.m')));                           % the stand-in comes first
S = static_test_settings();
S.parallel = false;
verifyTrue(tc, S.psd.run);                          % the PSD analysis fits specparam
err = MException('test_guards:none', 'setup_toolboxes did not stop');
try
    quiet(@() setup_toolboxes(S));
catch err
end
verifyEqual(tc, err.identifier, 'setup_toolboxes:specparam');
verifySubstring(tc, err.message, found);
verifySubstring(tc, err.message, sprintf('rmpath(genpath(''%s''))', fileparts(fileparts(fileparts(fileparts(found))))));
S.psd.run = false;                                  % no fit: no PSD analysis, no spectral profile
S.spectral_profile = false;                         % (static_test_settings: none), no IAF specparam check
S.iaf.checks = {'irasa'};
quiet(@() setup_toolboxes(S));
end

function remove_standin_fooof(d)
rmpath(d);
clear('process_fooof');
end
