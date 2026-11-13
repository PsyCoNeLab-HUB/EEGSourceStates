function rep = run_demo()
%RUN_DEMO The three stages on simulated recordings, and what they recovered.
%   rep = run_demo() simulates 16 + 16 recordings of 90 s (61 channels,
%   512 Hz, EEGLAB files) with three planted brain network states in the
%   beta band (13-20 Hz), more time in state 2 in the patients and, in the
%   patients, a correlation between that time and a symptom score; runs
%   stages 1-4 on the files as on real data; and compares what the
%   pipeline found with what was planted. No real data are needed, only
%   the toolboxes of the README, sections 1 and 2.
%   Outputs in simulated/demo/: eeg/ (the recordings), subject_table.csv,
%   truth.mat, results/ (every output of the three stages, as described in
%   the README) and results/recovery_report_<run>.md. A second call reuses
%   the simulated recordings and the stage 1 outputs.
%   The settings are the defaults of pipeline_settings.m with fewer
%   restarts, splits, surrogates and permutations, to finish in about 15
%   minutes on 8 workers: use the defaults for real analyses. What to
%   expect: the three states are found
%   (90% of the windows get their planted state; chance 34%), and the
%   planted effects are measured in their direction but, with 16
%   recordings per group, do not survive the correction for multiple
%   tests: coverage of state 2, patient - control, g = 0.64, p = 0.022,
%   q = 0.11 (occupancy 0.33 vs 0.45 planted); its correlation with the
%   score in the patients r = 0.56, p = 0.035, q = 0.79 (0.60 planted).
%   With 180 s recordings (30 min): g = 0.89, q = 0.30. The demo shows the
%   states and the outputs, not the power of a study.
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'simulation'));
S = pipeline_settings();
S.montages = {'EEGLAB_61'};                 % the cap of the simulated recordings
S.NCs = 2:5;  S.reps = 20;
S.stability = struct('splits', 10, 'reps', 10);
S.null_test = struct('n_surrogates', 19, 'reps', 5);
S.continuum_test = struct('n_null', 9, 'nulls', {{'recording', 'pooled'}}, 'n_windows', 5000, ...
    'reps', 5, 'splits', 4, 'stab_reps', 2);
S.n_perm = 1000;  S.nbs.perms = 500;
S.network_tests = struct('n_perm', 1000, 'n_boot', 100, 'min_windows', 10);
S.surrogate_variability_n = 1;
over = struct('n_per_group', [16, 16], 'duration_s', 90, 'groups', {{'control', 'patient'}});
t = tic;
rep = run_simulation_study('demo', {}, over, S);
fprintf(['\nDemo finished in %.0f min. Planted: 3 states; found: %d (stability).\n' ...
    'Windows given their planted state: %.0f%% (chance %.0f%%).\n'], toc(t) / 60, rep.K_chosen, ...
    100 * rep.accuracy_raw, 100 * rep.chance_raw);
if ~isempty(rep.group_effect)
    G = rep.group_effect;
    fprintf('Coverage of the state matched to planted state 2, patient - control: g = %.2f, family-wise p = %.4f\n', ...
        G.g(1), G.p_maxT_family(1));
end
for i = 1:height(rep.planted_corr)
    C = rep.planted_corr(i, :);
    fprintf('Its correlation with the planted symptom score (%s): r = %.2f, family-wise p = %.4f\n', ...
        C.CorrelationSet, C.r, C.p_maxT_family);
end
fprintf('Outputs and the recovery report: %s\n', fullfile(root, 'simulated', 'demo', 'results'));
end
