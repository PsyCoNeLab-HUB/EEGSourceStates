function S = settings_one_row_per_recording_paired(data, subject_table)
%SETTINGS_ONE_ROW_PER_RECORDING_PAIRED Patients at T0 and T1, one table row per recording, paired T1 - T0.
%   S = settings_one_row_per_recording_paired(data, subject_table): copy
%   this file, rename it (settings_mystudy.m) and edit the paths, columns
%   and scores. Every field not set here keeps the default of
%   pipeline_settings.m. docs/subject_tables.md (Example 2) explains each
%   setting. The examples of the other designs:
%     settings_bids.m                          one recording per subject, two groups compared
%     settings_one_row_per_subject_paired.m    this design, one row per subject
%     settings_no_subject_table.m              this design, no table (from the file names)
%     settings_group_by_change.m               two groups at T0 and T1, their changes compared
%   data           folder of the recordings (default /data/mystudy/cleaned),
%                  every patient recorded before (T0) and after (T1) a
%                  treatment:
%                    sub-001_T0_eeg.set  sub-001_T1_eeg.set
%                    sub-002_T0_eeg.set  sub-002_T1_eeg.set  ...
%   subject_table  one row per recording (default: subjects.csv in data):
%                    ID,subject,time,age,MADRS
%                    sub-001_T0,sub-001,T0,34,28
%                    sub-001_T1,sub-001,T1,34,15
%                    sub-002_T0,sub-002,T0,29,31
%                    sub-002_T1,sub-002,T1,29,22
%   The groups are the two time points (S.group_column = 'time'). The
%   analysis:
%     'T1 - T0'  the change from T0 to T1 in every patient, paired by
%                subject (sign flips of the differences; g_av and d_z);
%                S.covariates do not apply to a paired comparison, and age
%                does not change between the two recordings;
%   and the symptoms (MADRS) at T0 and at T1, each time point's recordings
%   with their own score, age partialled out. A patient with one recording
%   only is left out of the pairs (named).
%   Outputs in results/, next to data.
%       addpath('examples');  run_full_pipeline(settings_one_row_per_recording_paired('/data/mystudy/cleaned'));
S = pipeline_settings();
if nargin < 1 || isempty(data), data = '/data/mystudy/cleaned'; end
if nargin < 2 || isempty(subject_table), subject_table = fullfile(data, 'subjects.csv'); end
S.results       = fullfile(fileparts(data), 'results');   % outside the code folder

%% Recordings
S.data          = data;
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^(sub-\d+_T\d)';      % recording ID: subject and time (sub-001_T0)

%% Subject table: one row per recording, its ID column holds the recordings' IDs
S.subs_info     = subject_table;
S.id_column     = 'ID';
S.group_column  = 'time';
S.groups        = {'T0', 'T1'};          % reference first
% S.id_fields   = '(?<subject>sub-\d+)_(?<time>T\d)';   % the columns subject and time read from
%                                         % the file names instead (when the table lacks them)

%% Comparison and correlations
S.comparisons   = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});   % a paired comparison's own covariates
                                          % (one that changes between the recordings enters as its change)
S.covariates    = {};                     % group comparisons only (none here)
S.correlations  = struct('name', {'Symptoms at T0', 'Symptoms at T1'}, 'columns', {'^MADRS$', '^MADRS$'}, ...
    'subjects', {{'time', '==', 'T0'}, {'time', '==', 'T1'}}, 'covariates', {{'age'}, {'age'}}, ...
    'zero_as_missing', {false, false});
end
