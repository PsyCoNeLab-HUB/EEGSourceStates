function S = settings_one_row_per_recording(data, subject_table)
%SETTINGS_ONE_ROW_PER_RECORDING Two recordings per subject, one table row per recording, not paired.
%   S = settings_one_row_per_recording(data, subject_table): copy this file,
%   rename it (settings_mystudy.m) and edit the paths, columns, groups and
%   scores. Every field not set here keeps the default of pipeline_settings.m.
%   docs/subject_tables.md (Example 2) explains each setting. The examples
%   of the other designs:
%     settings_bids.m                          one recording per subject
%     settings_one_row_per_recording_paired.m  this table, T0 and T1 paired
%     settings_one_row_per_subject.m           one row per subject, not paired
%     settings_one_row_per_subject_paired.m    one row per subject, paired
%     settings_no_subject_table.m              no table: groups and times from the file names
%   data           folder of the recordings (default /data/mystudy/cleaned):
%                    sub-001_T0_eeg.set  sub-001_T1_eeg.set   (a patient)
%                    sub-002_T0_eeg.set  sub-002_T1_eeg.set   (a control)  ...
%   subject_table  one row per recording (default: subjects.csv in data):
%                    ID,subject,time,group,age,MADRS
%                    sub-001_T0,sub-001,T0,patient,34,28
%                    sub-001_T1,sub-001,T1,patient,34,15
%                    sub-002_T0,sub-002,T0,control,29,
%                    sub-002_T1,sub-002,T1,control,29,
%   The analysis: the groups compared at T0 only (a comparison of all the
%   recordings would count each subject twice; to use both time points,
%   pair them: settings_one_row_per_recording_paired.m), adjusted for age;
%   the symptoms (MADRS) of the patients at T0, age partialled out.
%   Outputs in results/, next to data.
%       addpath('examples');  run_full_pipeline(settings_one_row_per_recording('/data/mystudy/cleaned'));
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
S.group_column  = 'group';
S.groups        = {'control', 'patient'};   % reference group first
% S.id_fields   = '(?<subject>sub-\d+)_(?<time>T\d)';   % the columns subject and time read from
%                                         % the file names instead (when the table lacks them)

%% Comparisons and correlations
S.comparisons   = struct('name', 'patient - control at T0', ...
    'A', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, ...
    'B', {{'group', '==', 'control'; 'time', '==', 'T0'}});
S.covariates    = {'age'};
S.correlations  = struct('name', 'Symptoms at T0', 'columns', '^MADRS$', ...
    'subjects', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, 'covariates', {{'age'}}, ...
    'zero_as_missing', false);
end
