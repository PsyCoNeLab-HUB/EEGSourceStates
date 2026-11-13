function tests = test_simulation
%TEST_SIMULATION Tests of the simulator (simulation/+sim) and of the surrogates.
%   From the pipeline folder:  results = runtests('tests');  table(results)
%   The recordings are simulated on the 61-channel cap shipped with the
%   pipeline (EEGLAB_61), one channel per position, as
%   simulation/run_simulation_study does.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'simulation'));
tc.TestData.S = setup_toolboxes(dev_settings());
tc.TestData.S.montages = {'EEGLAB_61'};
tc.TestData.tmp = tempname;
mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
rmdir(tc.TestData.tmp, 's');
end

function test_simulated_dataset(tc)
% 2 + 2 recordings of 20 s: files stage 1 can read, with the cap's
% channels, the planted states in truth.mat and a subject table
S = tc.TestData.S;
p = sim.default_params(S);
p.out_dir = fullfile(tc.TestData.tmp, 'sim');
p.n_per_group = [2, 2];  p.duration_s = 20;  p.format = {'set', 'vhdr'};
truth = sim.simulate_dataset(S, p);
verifyEqual(tc, numel(truth.subjects), 4);
verifyEqual(tc, sum(truth.state_masks), [20 12 10]);          % DMN, VIS, SAL regions of the atlas
occ = vertcat(truth.subjects.occupancy_sampled);
verifyEqual(tc, sum(occ, 2), ones(4, 1), 'AbsTol', 1e-12);
verifyEqual(tc, numel(truth.subjects(1).labels_100Hz), 20 * 100);
T = readtable(fullfile(p.out_dir, 'subject_table.csv'), 'Delimiter', ';', 'TextType', 'string');
verifyEqual(tc, T.ID', ["control_001" "control_002" "patient_001" "patient_002"]);
verifyTrue(tc, all(isnan(T.PSYRATS_AudHall_Scale(T.group == "control"))));      % controls: no symptom scores
for f = {'control_001_sim.set', 'control_002_sim.vhdr'}
    eeg = get_eeg_data(fullfile(p.out_dir, 'eeg', f{1}), setfield(S, 'core_duration', [])); %#ok<SFLD>
    verifyEqual(tc, eeg.srate, 512);
    verifyEqual(tc, size(eeg.data), [61, 20 * 512]);
    verifyEqual(tc, sort(eeg.label(:))', sort(truth.channels));
end
end

function test_individual_bands_in_stage1(tc)
% simulated recordings with an alpha rhythm at a known IAF, and one
% without: stage 1 with individual bands (S.individual_bands) estimates the
% IAF (restingIAF, checks IRASA and specparam), anchors the alpha band on it
% (IAF +/- 2 bins of 1 Hz; windows of 6 cycles of the band's centre at IAF
% 10 Hz, the same for every recording), and leaves the
% recording without alpha out of the anchored band only; a second run
% skips everything (up to date)
S = tc.TestData.S;
p = sim.default_params(S);
p.out_dir = fullfile(tc.TestData.tmp, 'sim_alpha');
p.n_per_group = [1, 1];  p.duration_s = 40;  p.alpha_rms = 2;  p.seed = 5;
evalc('truth = sim.simulate_dataset(S, p);');
q = p;
q.out_dir = fullfile(tc.TestData.tmp, 'sim_no_alpha');
q.n_per_group = [1, 0];  q.alpha_rms = 0;
evalc('sim.simulate_dataset(S, q);');
S.individual_bands = true;
S.bands_individual = struct('name', {'alpha_iaf', 'beta2'}, 'fmin', {'iaf-bins', 20}, 'fmax', {'iaf+bins', 30});
S.results = fullfile(tc.TestData.tmp, 'results_iaf');
S.core_duration = [];  S.stop_on_error = true;
S = setup_toolboxes(S);
conn = fullfile(S.results, 'Connectivity');
file = @(rec, band) fullfile(conn, 'cmats', rec, ...
    sprintf('cmats_eloreta_EEGLAB_61_Desikan_Killiany_68_%s.mat', band));
for s = 1:2
    rec = [truth.subjects(s).id '_sim'];
    evalc('qc = run_pipeline([rec ''.set''], fullfile(p.out_dir, ''eeg''), conn, S);');
    verifyEqual(tc, qc.status, "ok");
    verifyLessThan(tc, abs(qc.iaf - truth.subjects(s).iaf), 0.3);
    L = load(file(rec, 'alpha_iaf'), 'info');
    verifyEqual(tc, L.info.band_hz, qc.iaf + [-2, 2], 'AbsTol', 1e-12);
    verifyEqual(tc, L.info.band_ref, [8, 12]);
    verifyEqual(tc, L.info.windows{2}.samples, ceil(6 / 10 * 512));
end
% the surrogate test of an individual band filters and windows each
% recording's surrogates with that recording's own edges (it used the
% band's settings, text such as 'iaf-bins'): as many windows as the data
subs = {[truth.subjects(1).id '_sim'], [truth.subjects(2).id '_sim']};
k = find(strcmp(S.conn, S.state_conn));
X = [];
for s = 1:2
    L = load(file(subs{s}, 'alpha_iaf'), 'cmats');
    W = permute(L.cmats{k}, [2 3 1]);
    W = reshape(W, [], size(W, 3));
    X = [X, W(tril(true(68), -1), :)]; %#ok<AGROW>
end
X = X ./ vecnorm(X, 2, 1);
S.null_test = struct('n_surrogates', 1, 'reps', 2);
S.parallel = false;
evalc('[T, D] = state_null_test(S, clustering_method(S), struct(''reps'', 2, ''max_iterations'', 100), 2, X, subs, ''eloreta'', ''alpha_iaf'');');
verifyEqual(tc, D.n_windows_surrogate, D.n_windows);
verifyEqual(tc, D.band_hz(1, :), truth_band(file(subs{1}, 'alpha_iaf')), 'AbsTol', 1e-12);
verifyTrue(tc, isfinite(T.real(1)) && isfinite(T.surrogate_mean(1)));
evalc('qc = run_pipeline(''control_001_sim.set'', fullfile(q.out_dir, ''eeg''), conn, S);');
verifyTrue(tc, isnan(qc.iaf));
verifyEqual(tc, qc.bands_skipped, "alpha_iaf");
verifyFalse(tc, isfile(file('control_001_sim', 'alpha_iaf')));
verifyTrue(tc, isfile(file('control_001_sim', 'beta2')));
evalc('qc = run_pipeline(''control_001_sim.set'', fullfile(q.out_dir, ''eeg''), conn, S);');
verifyEqual(tc, qc.status, "skipped (up to date)");
verifyTrue(tc, isnan(qc.iaf));
end

function test_phase_randomisation_keeps_cross_spectra(tc)
% the surrogates of the null test keep every spectrum and cross-spectrum
% (static connectivity) and destroy changes of the coupling over time
rng(3);
n = 4096;  t = (0:n - 1) / 256;
a = sin(2 * pi * 10 * t) .* (t < 8);                          % coupling only in the first half
X = [a + 0.3 * randn(1, n); 0.8 * circshift(a, 3) + 0.3 * randn(1, n); randn(1, n)];
Y = phase_randomise(X, RandStream('mrg32k3a', 'Seed', 1));
Fx = fft(X, [], 2);  Fy = fft(Y, [], 2);
verifyEqual(tc, abs(Fy), abs(Fx), 'RelTol', 1e-9, 'AbsTol', 1e-9);
verifyEqual(tc, Fy(1, :) .* conj(Fy(2, :)), Fx(1, :) .* conj(Fx(2, :)), 'AbsTol', 1e-6 * max(abs(Fx(:))) ^ 2);
e1 = std(Y(1, t < 8)) / std(Y(1, t >= 8));                     % the first half no longer stands out
verifyLessThan(tc, abs(log(e1)), abs(log(std(X(1, t < 8)) / std(X(1, t >= 8)))) / 2);
end

function e = truth_band(f)
L = load(f, 'info');
e = L.info.band_hz;
end
