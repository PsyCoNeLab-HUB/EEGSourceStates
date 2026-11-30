function S = settings_group_by_change(data, subject_table)
%SETTINGS_GROUP_BY_CHANGE Two groups at T0 and T1, one table row per subject, the change T1 - T0 compared between the groups.
%   S = settings_group_by_change(data, subject_table): copy this file,
%   rename it (settings_mystudy.m) and edit the paths, columns, groups and
%   scores. Every field not set here keeps the default of
%   pipeline_settings.m. docs/subject_tables.md (Example 5) explains each
%   setting. The examples of the other designs:
%     settings_bids.m                          one recording per subject, two groups compared
%     settings_one_row_per_recording_paired.m  one group at T0 and T1, one row per recording
%     settings_one_row_per_subject_paired.m    one group at T0 and T1, one row per subject
%     settings_no_subject_table.m              one group at T0 and T1, no table
%   data           folder of the recordings (default /data/mystudy/cleaned),
%                  every patient recorded before (T0) and after (T1) an
%                  active or a sham treatment:
%                    sub-001_T0_eeg.set  sub-001_T1_eeg.set   (active)
%                    sub-002_T0_eeg.set  sub-002_T1_eeg.set   (sham)  ...
%   subject_table  one row per subject, the score per time point (default:
%                  subjects.csv in data):
%                    ID,arm,age,MADRS T0,MADRS T1
%                    sub-001,active,34,28,15
%                    sub-002,sham,29,31,27
%   S.id_fields reads the columns subject and time from the file names;
%   S.table_id_field = 'subject': each recording takes its subject's row;
%   S.wide_by = 'time': "MADRS T0" and "MADRS T1" give a column MADRS with
%   each recording's own value (subject_table_used.csv in the folders of
%   the statistics and of the PSD analysis: check it first).
%   The groups are the two arms (S.group_column = 'arm'). The analysis:
%     'active - sham (change T1 - T0)'  each patient's change from T0 to
%                T1 (pair_by: the subject; change: the second condition to
%                the first), compared between the arms (group x change:
%                ANCOVA of the changes, adjusted for age, S.covariates);
%                a patient with one recording only is left out (named);
%   and the symptoms (MADRS) of all the patients at T0, before the
%   treatment, age partialled out. The change within one arm is a paired
%   comparison with the arm on both sides:
%     struct('name', 'active: T1 - T0', 'A', {{'time','==','T1'; 'arm','==','active'}}, ...
%         'B', {{'time','==','T0'; 'arm','==','active'}}, 'pair_by', 'subject', 'change', {{}}, 'covariates', {{}})
%   (comparisons of different kinds in one struct array: give every one
%   the fields pair_by, change and covariates). Outputs in results/, next
%   to data.
%       addpath('examples');  run_full_pipeline(settings_group_by_change('/data/mystudy/cleaned'));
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
S.group_column   = 'arm';
S.groups         = {'sham', 'active'};   % reference group first

%% Comparison and correlations
S.comparisons    = struct('name', 'active - sham (change T1 - T0)', ...
    'A', {{'arm', '==', 'active'}}, 'B', {{'arm', '==', 'sham'}}, ...
    'pair_by', 'subject', 'change', {{{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, 'covariates', {{}});
S.covariates     = {'age'};              % the group x change comparison (ANCOVA of the changes)
S.correlations   = struct('name', 'Symptoms at T0', 'columns', '^MADRS$', ...
    'subjects', {{'time', '==', 'T0'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
end
