function tests = test_ground_truth
%TEST_GROUND_TRUTH Stages 1 and 3 recover planted states from files; scrambled channels do not.
%   From the pipeline folder:  results = runtests('tests/test_ground_truth.m')
%   Six recordings (3 + 3, 90 s) are simulated with three planted beta
%   states (sim.simulate_dataset: DMN, VIS and SAL networks, the positive
%   control) and written as EEGLAB files; stages 1 and 3 run on them as on
%   real data (default settings, fewer restarts and splits). The states
%   must be found from the files: at the planted number of states most
%   windows get their planted state, that number is stable across split
%   halves, and stability chooses it or one fewer (two states merged), never
%   more. The same recordings with their channel labels shuffled must fail:
%   windows near chance and no stable number of states. Only simulated
%   data are used.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'simulation'));
tc.TestData.S = setup_toolboxes(dev_settings());
tc.TestData.S.montages = {'EEGLAB_61'};      % the shipped 61-channel cap, as run_simulation_study
tc.TestData.S.bands = struct('name', {'beta1'}, 'fmin', {13}, 'fmax', {20});   % the band of the planted states
tc.TestData.tmp = tempname;
mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
rmdir(tc.TestData.tmp, 's');
end

function test_planted_states_recovered_and_scrambled_channels_fail(tc)
S = tc.TestData.S;
p = sim.default_params(S);
p.out_dir = fullfile(tc.TestData.tmp, 'sim');
p.n_per_group = [3, 3];  p.duration_s = 90;  p.seed = 7;
evalc('truth = sim.simulate_dataset(S, p);');
% the same files with their channel labels shuffled (data rows unchanged)
scrambled = fullfile(tc.TestData.tmp, 'scrambled');
mkdir(scrambled);
rs = RandStream('mrg32k3a', 'Seed', 5);
for f = dir(fullfile(p.out_dir, 'eeg', '*.set'))'
    L = load(fullfile(f.folder, f.name), '-mat');
    EEG = L.EEG;
    lab = {EEG.chanlocs.labels};
    [EEG.chanlocs.labels] = lab{randperm(rs, numel(lab))};
    save(fullfile(scrambled, f.name), 'EEG', '-v7');
end
% Margins from seeds 1-10 of this simulation, in brackets:
% at the planted k = 3 the states are recovered in every seed, and stability
% never chooses more states than were planted (k = 3 in six seeds, k = 2,
% two states merged, in four: choose_k). The resemblance of each recovered
% map to its planted network is reported by evaluate_simulation, not tested
% (smallest per state 0.0004-0.23, no better than the scrambled channels).
[rep, stab] = run_and_score(S, p, fullfile(p.out_dir, 'eeg'), fullfile(tc.TestData.tmp, 'results'), truth);
verifyGreaterThan(tc, rep.planted_k.accuracy_raw, 0.7);             % [0.84 0.92]; chance 0.35
verifyGreaterThan(tc, rep.planted_k.ari_raw, 0.4);                  % [0.57 0.77]
verifyGreaterThan(tc, stab.stability(stab.K == 3), 0.5);            % [0.70 0.93]
verifyTrue(tc, ismember(rep.K_chosen, [2, 3]));                     % never more than planted
[bad, stab_bad] = run_and_score(S, p, scrambled, fullfile(tc.TestData.tmp, 'results_scrambled'), truth);
verifyLessThan(tc, bad.planted_k.accuracy_raw, 0.6);                % [0.39 0.47]: near chance
verifyLessThan(tc, bad.planted_k.ari_raw, 0.15);                    % [0.01 0.05]
verifyLessThan(tc, max(stab_bad.stability), 0.3);                   % [-0.03 0.09] at every k
end

function [rep, stab] = run_and_score(S, p, data, results, truth)
% stages 1 and 3 on the simulated recordings of DATA, scored against TRUTH;
% STAB: each k's split-half stability (K, stability of k_criteria_<tag>.csv)
S.data = data;
S.file_pattern = {'*_sim.set'};  S.id_regexp = '^(.+?)_sim$';
S.subs_info = fullfile(p.out_dir, 'subject_table.csv');
S.id_column = 'ID';  S.group_column = 'group';  S.groups = p.groups;
S.results = results;
S.core_duration = [];  S.parallel = false;  S.NCs = 2:5;  S.reps = 20;
S.stability = struct('splits', 4, 'reps', 10);  S.null_test.n_surrogates = 0;
S.continuum_test.n_null = 0;                     % not scored here (test_stage3, test_integration);
S.label_sets = {'raw'};                          % at full size it took hours on a busy machine
evalc('run_all(S); compute_modkmeans_states_meta_crit(S);');
rep = evaluate_simulation(setup_toolboxes(S), truth);
f = dir(fullfile(results, '**', 'k_criteria_*.csv'));
stab = readtable(fullfile(f(1).folder, f(1).name));
stab = stab(:, {'K', 'stability'});
end
