function S = settings_one_row_per_subject_paired(data, subject_table)
%SETTINGS_ONE_ROW_PER_SUBJECT_PAIRED Patients at T0 and T1, one table row per subject, paired T1 - T0.
%   S = settings_one_row_per_subject_paired(data, subject_table): copy this
%   file, rename it (settings_mystudy.m) and edit the paths, columns and
%   scores. Every field not set here keeps the default of
%   pipeline_settings.m. docs/subject_tables.md (Example 3) explains each
%   setting. The examples of the other designs:
%     settings_bids.m                          one recording per subject, two groups compared
%     settings_one_row_per_recording_paired.m  this design, one row per recording
%     settings_no_subject_table.m              this design, no table (from the file names)
%     settings_group_by_change.m               two groups at T0 and T1, their changes compared
%   data           folder of the recordings (default /data/mystudy/cleaned),
%                  every patient recorded before (T0) and after (T1) a
%                  treatment:
%                    sub-001_T0_eeg.set  sub-001_T1_eeg.set
%                    sub-002_T0_eeg.set  sub-002_T1_eeg.set  ...
%   subject_table  one row per subject, the score per time point (default:
%                  subjects.csv in data):
%                    ID,age,MADRS T0,MADRS T1
%                    sub-001,34,28,15
%                    sub-002,29,31,22
%   S.id_fields reads the columns subject and time from the file names;
%   S.table_id_field = 'subject': each recording takes its subject's row;
%   S.wide_by = 'time': "MADRS T0" and "MADRS T1" give a column MADRS with
%   each recording's own value. The table used, one row per recording, is
%   written to subject_table_used.csv in the folders of the statistics and
%   of the PSD analysis (check it before reading any result).
%   The analysis is that of settings_one_row_per_recording_paired.m, with
%   the same results: the groups are the two time points (S.group_column =
%   'time', the column made from the file names);
%     'T1 - T0'  the change from T0 to T1 in every patient, paired by
%                subject (sign flips of the differences; g_av and d_z);
%                S.covariates do not apply to a paired comparison;
%   and the symptoms (MADRS) at T0 and at T1, each time point's recordings
%   with their own score, age partialled out. '^MADRS$' selects the
%   per-recording column only ('^MADRS' would also test MADRS T0 and
%   MADRS T1 against every recording). Outputs in results/, next to data.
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
S.group_column   = 'time';
S.groups         = {'T0', 'T1'};         % reference first

%% Comparison and correlations
S.comparisons    = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});   % a score that changes between the
                                         % recordings can be a covariate through its per-recording
                                         % column ({{'MADRS'}}: it enters as its change)
S.covariates     = {};                   % group comparisons only (none here)
S.correlations   = struct('name', {'Symptoms at T0', 'Symptoms at T1'}, 'columns', {'^MADRS$', '^MADRS$'}, ...
    'subjects', {{'time', '==', 'T0'}, {'time', '==', 'T1'}}, 'covariates', {{'age'}, {'age'}}, ...
    'zero_as_missing', {false, false});
end
