function S = settings_openneuro(data, subject_table)
%SETTINGS_OPENNEURO Example settings for two public OpenNeuro datasets of resting EEG.
%   S = settings_openneuro(data, subject_table): the defaults of
%   pipeline_settings.m and what differs for these data.
%   Data: two public datasets of eyes-open resting EEG (Salisbury, Seebold,
%   Coffman; CC0), 60-channel 10-10 caps recorded with an Elekta Neuromag
%   system at 1000 Hz, about 5 minutes each:
%     D1  ds003944, "EEG: First Episode Psychosis vs. Control Resting Task 1"
%         (doi:10.18112/openneuro.ds003944.v1.0.0), 77 recordings
%     D2  ds003947, "EEG: First Episode Psychosis vs. Control Resting Task 2"
%         (doi:10.18112/openneuro.ds003947.v1.0.0), 61 recordings
%   data           folder of the cleaned recordings, EEGLAB .set named
%                  sub-<ID>_task-Rest_eeg_ready.set, directly in it or in
%                  subfolders (default: <project>/Datasets_OpenNeuro, with
%                  Datasets_1/ and Datasets_2/). OpenNeuro distributes the
%                  raw BrainVision files and the pipeline does not clean
%                  data: clean the recordings beforehand and save them as
%                  above.
%   subject_table  your own subject table for these recordings (the
%                  pipeline does not read the OpenNeuro phenotype files),
%                  one row per recording (default: subjects.csv in
%                  data), with the columns: participant_id, type (Control or
%                  Psychosis), age, gender, dataset (D1 or D2), CPZ_at_scan
%                  (chlorpromazine-equivalent dose at the recording;
%                  0 = unmedicated), the SAPS and SANS global items (SAPS_*,
%                  SANS_*), the positive, negative and disorganisation
%                  dimensions (POS_SYMPT, NEG_SYMPT, DISORGANIZATION) and the
%                  MATRICS domain T-scores (SPEEDTSCR, ATT_VIGTSCR, ...).
%   This example: every channel at its template 10-05 position (the two
%   caps share 49 channels); the first 300 s; alpha 7-13 Hz (more bands:
%   uncomment below); PLV, wPLI and AEC, states from wPLI; Psychosis -
%   Control and, in the patients, Medicated - Unmedicated, adjusted for
%   age, sex and dataset; correlations in the patients with symptoms and
%   cognition, age and dataset partialled out, then also CPZ (pooling the
%   datasets assumes that no participant is in both: their IDs differ).
%   Outputs in results_openneuro/.
%       addpath('examples');  S = setup_toolboxes(settings_openneuro('/data/openneuro_fep'));
%       run_all(S);  compute_modkmeans_states_meta_crit(S);  run_statistics(S);
S = pipeline_settings();
project = fileparts(S.root);
if nargin < 1 || isempty(data), data = fullfile(project, 'Datasets_OpenNeuro'); end
if nargin < 2 || isempty(subject_table), subject_table = fullfile(data, 'subjects.csv'); end
S.results = fullfile(S.root, 'results_openneuro');

%% Recordings
S.data          = data;
S.file_pattern  = {'*_eeg_ready.set', '*/*_eeg_ready.set'};   % in data or one subfolder down
S.id_regexp     = '^(sub-[0-9]+A?)_';
S.srate         = 1000;
S.core_start    = 0;
S.core_duration = 300;
S.montages      = {'ASA_10-05_343'};   % each recording's own labels at the template positions
S.bands         = struct('name', {'alpha'}, 'fmin', {7}, 'fmax', {13});
% more bands:
% S.bands = struct('name', {'delta', 'theta', 'alpha', 'beta'}, 'fmin', {1, 4, 7, 12}, 'fmax', {4, 8, 13, 30});
S.conn          = {'plv', 'wpli', 'aec'};
S.state_conn    = 'wpli';

%% Subject table, comparisons, correlations
S.subs_info     = subject_table;
S.id_column     = 'participant_id';
S.group_column  = 'type';
S.groups        = {'Control', 'Psychosis'};
S.comparisons   = struct('name', {'Psychosis - Control', 'Medicated - Unmedicated'}, ...
    'A', {{'type', '==', 'Psychosis'}, {'type', '==', 'Psychosis'; 'CPZ_at_scan', '>', 0}}, ...
    'B', {{'type', '==', 'Control'}, {'type', '==', 'Psychosis'; 'CPZ_at_scan', '==', 0}});
S.covariates    = {'age', 'gender', 'dataset'};
S.correlations  = struct( ...
    'name',       {'Symptoms', 'Cognition'}, ...
    'columns',    {'^(SAPS_|SANS_)|^(POS_SYMPT|NEG_SYMPT|DISORGANIZATION)$', ...
                   '^(SPEED|ATT_VIG|WM|VERB|VIS|RPS|SOCCOG|OVERALL)TSCR$'}, ...
    'subjects',   {{'type', '==', 'Psychosis'}, {'type', '==', 'Psychosis'}}, ...
    'covariates', {{'age', 'dataset'}, {'age', 'dataset'}}, ...   % patients of both datasets pooled
    'zero_as_missing', {false, false});
S.covariate_sets = struct('name', {'Symptoms, CPZ adjusted', 'Cognition, CPZ adjusted'}, ...
    'correlations', {'Symptoms', 'Cognition'}, ...
    'covariates', {{'age', 'dataset', 'CPZ_at_scan'}, {'age', 'dataset', 'CPZ_at_scan'}}, ...
    'columns', {'', ''});
S.n_perm = 50000;               % many families: the PSD statistics alone have 2 levels x 27 measures and
                                % bands x 6 comparisons and correlation sets = 324; with 50,000
                                % permutations a family is selected alone when at most 6 permutations
                                % reach its largest statistic (at 10,000: only when none does;
                                % docs/validation.md, "Permutation resolution"). The start of the
                                % statistics still warns (fewer than 9): about 65,000 would leave that room
% S.duration_strata = 'dataset';   % option: the rank checks of state durations within each
%                                   % dataset
end
