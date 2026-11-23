function S = dev_settings()
%DEV_SETTINGS Settings of the tests: eight OpenNeuro recordings, or simulated stand-ins.
%   S = dev_settings(): the template (pipeline_settings) and the layout of
%   the tests' recordings (example_recordings): cleaned copies (EEGLAB,
%   <name>_task-Rest_eeg_ready.set, 1000 Hz, 60 channels of a 10-10 cap
%   taken at their template 10-05 positions) of eight recordings of the
%   OpenNeuro dataset ds003944 (eyes-open rest; 4 controls, 4 patients with
%   first-episode psychosis), read from <project>/Datasets_OpenNeuro/Datasets_1
%   (the layout of examples/settings_openneuro.m). When they are not there, or with
%   EEGSOURCESTATES_TESTS_SIMULATED=1, simulated stand-ins with the same names,
%   channels and sampling rate, so no data are needed. The subject table of
%   the eight (ID, group, age, sex) is written by example_recordings from the
%   dataset's participants.tsv. The groups, comparison, covariates and
%   correlation sets are those of the tests' simulated subject tables
%   (sim.simulate_subject_table).
S = pipeline_settings();
project = fileparts(S.root);

%% Recordings
S.data          = fullfile(project, 'Datasets_OpenNeuro', 'Datasets_1');
S.file_pattern  = {'*_task-Rest_eeg_ready.set'};
S.id_regexp     = '^(sub-[0-9]+A?)_';
S.srate         = [];           % any rate: 1000 Hz, and the simulated recordings of some tests
S.core_duration = 300;
S.montages      = {'ASA_10-05_343'};   % each recording's labels at the template positions

%% Subject table and groups
h = hash_text(char(S.root));
S.subs_info     = fullfile(tempdir, ['EEGSourceStates_test_recordings_' h(1:8)], 'subjects.csv');   % example_recordings
S.id_column     = 'ID';
S.group_column  = 'group';
S.groups        = {'control', 'patient'};
S.language_file = fullfile(S.root, '4- Analysis', ...
    'DK_atlas_and_core_and_extended_language_networks_EXTENDED_LISTS.xlsx');

%% Comparisons and correlations (columns of sim.simulate_subject_table)
S.comparisons   = struct('name', {'patient - control'}, ...
    'A', {{'group', '==', 'patient'}}, 'B', {{'group', '==', 'control'}});
S.covariates    = {'age'};
S.correlations  = struct( ...
    'name',       {'MCCB', 'Psychopathology'}, ...
    'columns',    {'^MCCB_(SPEED|ATT_VIG|WM|VERB|VIS|RPS|SOCCOG|OVERALL)_TSCR$', '^(PSYRATS|BNSS|TLC|PSP)'}, ...
    'subjects',   {{'group', '==', 'patient'}, {'group', '==', 'patient'}}, ...
    'covariates', {{'age'}, {'age'}}, ...
    'zero_as_missing', {false, false});   % 0 is a valid score
S.covariate_sets = struct('name', {'TLC adjusted'}, ...
    'correlations', {'Psychopathology'}, ...
    'covariates', {{'age', 'MCCB_OVERALL_TSCR', 'PSYRATS_AudHall_Scale', 'PSYRATS_Delusion_Scale', ...
                    'BNSS_Motiv-Pleasure_Deficit', 'BNSS_EmotExpress_Deficit'}}, ...
    'columns', {'^TLC$'});
end
