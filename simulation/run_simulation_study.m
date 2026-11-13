function rep = run_simulation_study(name, stages, overrides, S, results_folder)
%RUN_SIMULATION_STUDY Simulate a dataset, run the three stages on it, score the result.
%   rep = run_simulation_study('sim_states') simulates 16 + 16 recordings
%   with three planted states (DMN, VIS and SAL networks coupled in beta1),
%   a higher occupancy of state 2 in the second group (patients) and a
%   correlation between state-2 occupancy and PSYRATS_AudHall_Scale in that
%   group; runs stages 1-4 exactly as on real data; and compares what the
%   pipeline found with what was planted:
%   simulated/<name>/results/recovery_report_<run>.md.
%   rep = run_simulation_study('sim_null'): the same with identical groups
%   and no planted correlation (every significant result is a false
%   positive). rep = run_simulation_study('sim_weak'): states made of phase
%   coupling only (no amplitude change), the hard case.
%   stages     any of 'simulate', 'pipeline', 'evaluate' (default all;
%              existing simulated recordings are reused)
%   overrides  struct of sim.default_params fields to change
%   S          the settings to analyse with (default pipeline_settings
%              with the 61-channel cap 'EEGLAB_61': the recordings are
%              simulated on every channel of S.montages{1}); the paths of
%              the simulated dataset, the band of the planted states
%              (p.band, beta1 13-20 Hz), and the comparison and
%              correlations of the simulated subject table are set here.
%              For example, to compare clustering methods on the same data:
%                S = pipeline_settings();  S.montages = {'EEGLAB_61'};
%                S.clustering = 'kmeans_correlation';
%                run_simulation_study('sim_states', {'pipeline', 'evaluate'}, [], S)
%              (stage 1 is reused; each method has its own run folder).
%   results_folder  name of the results folder in simulated/<name>/
%              (default 'results'): another folder for settings that change
%              stage 1, e.g. the filter (S.filter_transition, S.filter_span)
if nargin < 1 || isempty(name), name = 'sim_states'; end
if nargin < 2 || isempty(stages), stages = {'simulate', 'pipeline', 'evaluate'}; end
if nargin < 3 || isempty(overrides), overrides = struct(); end
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(root, here);
if nargin < 4 || isempty(S)
    S = pipeline_settings();
    S.montages = {'EEGLAB_61'};        % not the 343 template positions: one simulated channel per position
end
S = setup_toolboxes(S);

p = sim.default_params(S);
p.name = name;
p.out_dir = fullfile(root, 'simulated', name);
switch name
    case 'sim_states'                  % positive control (defaults)
    case 'sim_null'                    % same states, no group or clinical effect
        p.occupancy = repmat(p.occupancy(1, :), 2, 1);
        p.table.planted_r = 0;
        p.seed = 2;
    case 'sim_weak'                    % coupling without amplitude change
        p.coupling = 0.8;
        p.state_gain = 1;
        p.seed = 3;
end
for f = fieldnames(overrides)', p.(f{1}) = overrides.(f{1}); end
S.bands = struct('name', 'beta1', 'fmin', p.band(1), 'fmax', p.band(2));   % the band of the planted states
if ~isequal(p.band, [13, 20]), S.bands.name = 'planted'; end

S.data = fullfile(p.out_dir, 'eeg');
S.file_pattern = {'*_sim.set', '*_sim.edf', '*_sim.bdf', '*_sim.vhdr'};
S.id_regexp = '^(.+?)_sim$';
S.subs_info = fullfile(p.out_dir, 'subject_table.csv');
S.id_column = 'ID';  S.group_column = 'group';  S.groups = p.groups;
% the simulated table has the layout of a clinical study's table
% (sim.simulate_subject_table): the last group against the first, and the
% correlations with its scores in the last group (the planted one:
% PSYRATS_AudHall_Scale)
g = p.groups;
S.comparisons = struct('name', sprintf('%s - %s', g{end}, g{1}), ...
    'A', {{'group', '==', g{end}}}, 'B', {{'group', '==', g{1}}});
S.covariates = {'age'};
S.correlations = struct('name', {'MCCB', 'Psychopathology'}, ...
    'columns', {'^MCCB_(SPEED|ATT_VIG|WM|VERB|VIS|RPS|SOCCOG|OVERALL)_TSCR$', '^(PSYRATS|BNSS|TLC|PSP)'}, ...
    'subjects', {{'group', '==', g{end}}, {'group', '==', g{end}}}, ...
    'covariates', {{'age'}, {'age'}}, 'zero_as_missing', {false, false});
S.covariate_sets = struct('name', {}, 'correlations', {}, 'covariates', {}, 'columns', {});
if nargin < 5 || isempty(results_folder), results_folder = 'results'; end
S.results = fullfile(p.out_dir, results_folder);

if ismember('simulate', stages)
    if isfile(fullfile(p.out_dir, 'truth.mat'))
        fprintf('Simulated data exist in %s (delete the folder to simulate again)\n', p.out_dir);
    else
        fprintf('Simulating %s: %d + %d recordings\n', name, p.n_per_group);
        sim.simulate_dataset(S, p);
    end
end
if ismember('pipeline', stages)
    S = setup_toolboxes(S);                % puts the stage functions on the path
    S.psd.run = false;                     % the simulations evaluate connectivity (the PSD step: tests/test_psd.m)
    run_full_pipeline(S);                  % stages 1, 3 and 4
end
rep = [];
if ismember('evaluate', stages)
    T = load(fullfile(p.out_dir, 'truth.mat'), 'truth');
    S = setup_toolboxes(S);
    rep = evaluate_simulation(S, T.truth);
    [~, run] = fileparts(bns_run_dir(S));
    file = fullfile(S.results, ['recovery_report_' run '.md']);
    write_report(rep, T.truth, S, file);
    fprintf('Recovery report: %s\n', file);
end
end

function write_report(rep, truth, S, file)
% the recovery report, in markdown
p = truth.params;
fid = fopen(file, 'w');
c = onCleanup(@() fclose(fid));
w = @(varargin) fprintf(fid, varargin{:});
w('# Simulation study: %s\n\nGenerated %s. All data are simulated.\n\n', p.name, char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
w('## What was planted\n\n');
w('- %d + %d recordings (%s / %s), %g s at %g Hz, %d channels (%s)\n', p.n_per_group, p.groups{:}, ...
    p.duration_s, p.srate, numel(truth.channels), truth.montage);
w('- %d states: networks %s coupled in %g-%g Hz (weight %.2f, amplitude x%g); segments %.2f s on average\n', ...
    numel(p.state_networks), strjoin(p.state_networks, ', '), p.band, p.coupling, p.state_gain, p.mean_segment_s);
w('- occupancy %s: %s; %s: %s\n', p.groups{1}, mat2str(p.occupancy(1, :), 2), p.groups{2}, mat2str(p.occupancy(2, :), 2));
w('- planted correlation in %s of state-2 occupancy with PSYRATS_AudHall_Scale: r = %.2f\n\n', p.groups{2}, p.table.planted_r);
w('## Stage 3: were the states found?\n\n');
w('Clustering: %s; number of states: %s. Chosen: %d (planted %d).\n\n', rep.clustering, S.k_selection, ...
    rep.K_chosen, rep.K_planted);
w('| | at chosen k | at planted k |\n|---|---|---|\n');
pk = struct('r_match', nan(1, rep.K_planted), 'accuracy_raw', NaN, 'chance_raw', NaN, 'occupancy_r', nan(1, rep.K_planted));
if isfield(rep, 'planted_k'), pk = rep.planted_k; end
w('| r_match | %s | %s |\n', num2str(rep.r_match, '%.2f  '), num2str(pk.r_match, '%.2f  '));
w('| accuracy, raw labels (chance) | %.2f (%.2f) | %.2f (%.2f) |\n', rep.accuracy_raw, rep.chance_raw, pk.accuracy_raw, pk.chance_raw);
w('| accuracy, smoothed labels (chance) | %.2f (%.2f) | |\n', rep.accuracy_smoothed, rep.chance_smoothed);
w('| occupancy_r | %s | %s |\n\n', num2str(rep.occupancy_r, '%.2f  '), num2str(pk.occupancy_r, '%.2f  '));
w(['r_match: correlation of each planted network pattern with its matched map; accuracy: share of ' ...
   'windows labelled with the planted state; chance: share expected from the label frequencies alone; ' ...
   'occupancy_r: correlation across subjects of recovered and true time in each state.\n\n']);
if ~isempty(rep.null_test)
    w(['Surrogate test (%d phase-randomised datasets; the test is the mean fit, the other criteria are descriptive):\n\n' ...
       '| criterion | real | surrogates | z | p | excess | relative excess |\n|---|---|---|---|---|---|---|\n'], ...
        rep.null_test.n_surrogates(1));
    for i = 1:height(rep.null_test)
        r = rep.null_test(i, :);
        w('| %s | %.4g | %.4g ± %.2g | %.1f | %.3f | %.3g | %.3g |\n', r.criterion, r.real, r.surrogate_mean, ...
            r.surrogate_sd, r.z, r.p, r.excess, r.relative_excess);
    end
    w('\n');
end
w('## Stage 4: were the effects found?\n\n');
G = rep.group_effect;
if ~isempty(G)
    w('- Coverage of the state matched to planted state 2 (%s): t = %.2f, p = %.4f, max-T p = %.4f, q = %.4f, g = %.2f\n', ...
        G.Comparison(1), G.t(1), G.p_unc(1), G.p_maxT(1), G.q_fdr(1), G.g(1));
end
w('- group tests with q < %.2f: %d of %d\n', S.alpha, rep.n_group_significant_fdr, rep.n_group_tests);
C = rep.planted_corr;
for i = 1:height(C)
    w('- PSYRATS_AudHall_Scale x Coverage (state matched to 2), set %s: r = %.2f, p = %.4f, q = %.3f, n = %d\n', ...
        C.CorrelationSet(i), C.r(i), C.p_unc(i), C.q_fdr(i), C.n(i));
end
w('- correlations null by construction: %d tests, %.1f%% with p < %.2f, %d with q < %.2f\n', rep.n_null_corr, ...
    100 * rep.null_corr_p_below_alpha, S.alpha, rep.null_corr_significant, S.alpha);
end
