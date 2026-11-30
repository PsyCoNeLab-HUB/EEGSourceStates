function S = settings_one_row_per_subject_paired(data, subject_table)
%SETTINGS_ONE_ROW_PER_SUBJECT_PAIRED Two recordings per subject, one table row per subject, paired.
%   S = settings_one_row_per_subject_paired(data, subject_table): copy this
%   file, rename it (settings_mystudy.m) and edit the paths, columns, groups
%   and scores. Every field not set here keeps the default of
%   pipeline_settings.m. docs/subject_tables.md (Example 5) explains each
%   setting. The examples of the other designs:
%     settings_bids.m                          one recording per subject
%     settings_one_row_per_recording.m         one row per recording, not paired
%     settings_one_row_per_recording_paired.m  one row per recording, paired
%     settings_one_row_per_subject.m           this table, not paired
%     settings_no_subject_table.m              no table: groups and times from the file names
%   data           folder of the recordings (default /data/mystudy/cleaned):
%                    sub-001_T0_eeg.set  sub-001_T1_eeg.set   (a patient)
%                    sub-002_T0_eeg.set  sub-002_T1_eeg.set   (a control)  ...
%   subject_table  one row per subject, the score per time point (default:
%                  subjects.csv in data):
%                    ID,group,age,MADRS T0,MADRS T1
%                    sub-001,patient,34,28,15
%                    sub-002,control,29,,
%   S.id_fields reads the columns subject and time from the file names;
%   S.table_id_field = 'subject': each recording takes its subject's row;
%   S.wide_by = 'time': "MADRS T0" and "MADRS T1" give a column MADRS with
%   each recording's own value. The table used, one row per recording, is
%   written to subject_table_used.csv in the folders of the statistics and
%   of the PSD analysis (check it before reading any result).
%   The analysis (as settings_one_row_per_recording_paired.m), two paired
%   comparisons (pair_by = 'subject', the column made from the file names,
%   the same for both recordings of a subject):
%     'T1 - T0'  the change from T0 to T1 in every subject (sign flips of
%                the differences; no covariate);
%     'patient - control (change T1 - T0)'  each subject's change, compared
%                between the groups (group x change: ANCOVA of the changes,
%                adjusted for age, S.covariates);
%   and the symptoms (MADRS) of the patients at T0, age partialled out.
%   A score that changes between the recordings can be a paired covariate
%   through its per-recording column ('covariates', {{'MADRS'}}: it enters
%   as its change, T1 - T0). Outputs in results/, next to data.
%       addpath('examples');  run_full_pipeline(settings_one_row_per_subject_paired('/data/mystudy/cleaned'));
S = pipeline_settings();
if nargin < 1 || isempty(data), data = '/data/mystudy/cleaned'; end
if nargin < 2 || isempty(subject_table), subject_table = fullfile(data, 'subjects.csv'); end
S.results        = fullfile(fileparts(data), 'results');   % outside the code folder

%% Recordings
S.data           = data;
S.file_pattern   = {'*_eeg.set'};
S.id_regexp      = '^(sub-\d+_T\d)';     % recording ID: subject and time (sub-001_T0)
S.id_fields      = '(?<subject>sub-\d+)_(?<time>T\d)';   % columns subject and time from the file names

%% Subject table: one row per subject, its ID column holds the subjects
S.subs_info      = subject_table;
S.id_column      = 'ID';
S.table_id_field = 'subject';            % the token of S.id_fields that holds the subject
S.wide_by        = 'time';               % "MADRS T0", "MADRS T1" give MADRS
S.group_column   = 'group';
S.groups         = {'control', 'patient'};   % reference group first

%% Comparisons and correlations
S.comparisons    = struct( ...
    'name',       {'T1 - T0', 'patient - control (change T1 - T0)'}, ...
    'A',          {{'time', '==', 'T1'}, {'group', '==', 'patient'}}, ...
    'B',          {{'time', '==', 'T0'}, {'group', '==', 'control'}}, ...
    'pair_by',    {'subject', 'subject'}, ...
    'change',     {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, ...   % second condition to first
    'covariates', {{}, {}});
S.covariates     = {'age'};              % the group x change comparison
S.correlations   = struct('name', 'Symptoms at T0', 'columns', '^MADRS$', ...
    'subjects', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, 'covariates', {{'age'}}, ...
    'zero_as_missing', false);
end
