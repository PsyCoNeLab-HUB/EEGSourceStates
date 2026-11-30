function S = settings_no_subject_table(data)
%SETTINGS_NO_SUBJECT_TABLE Patients at T0 and T1, no subject table (subjects and times from the file names), paired T1 - T0.
%   S = settings_no_subject_table(data): copy this file, rename it
%   (settings_mystudy.m) and edit the paths and the patterns. Every field
%   not set here keeps the default of pipeline_settings.m.
%   docs/subject_tables.md (Example 4) explains each setting. The examples
%   of the other designs:
%     settings_bids.m                          one recording per subject, two groups compared
%     settings_one_row_per_recording_paired.m  this design, one row per recording
%     settings_one_row_per_subject_paired.m    this design, one row per subject
%     settings_group_by_change.m               two groups at T0 and T1, their changes compared
%   data  folder of the recordings (default /data/mystudy/cleaned), every
%         patient recorded before (T0) and after (T1) a treatment, the
%         subject and the time in each file name:
%           sub-001_T0_eeg.set  sub-001_T1_eeg.set
%           sub-002_T0_eeg.set  sub-002_T1_eeg.set  ...
%   Without a table (S.subs_info = '') the table is built from the file
%   names: one row per recording, the columns of S.id_fields (subject,
%   time); the groups are the values of the token named as S.group_column
%   (the two time points). No covariates and no correlations: there are no
%   scores.
%   The analysis (that of settings_one_row_per_recording_paired.m without
%   the scores): the change from T0 to T1 in every patient, paired by
%   subject (sign flips of the differences; g_av and d_z). Outputs in
%   results/, next to data.
%       addpath('examples');  run_full_pipeline(settings_no_subject_table('/data/mystudy/cleaned'));
S = pipeline_settings();
if nargin < 1 || isempty(data), data = '/data/mystudy/cleaned'; end
S.results       = fullfile(fileparts(data), 'results');   % outside the code folder

%% Recordings
S.data          = data;
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^(sub-\d+_T\d)';      % recording ID: subject and time (sub-001_T0)

%% No subject table: the columns from the file names
S.subs_info     = '';
S.id_column     = 'ID';
S.id_fields     = '(?<subject>sub-\d+)_(?<time>T\d)';   % columns subject and time
S.group_column  = 'time';                % the groups from the token time
S.groups        = {'T0', 'T1'};          % reference first

%% Comparison
S.comparisons   = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
S.covariates    = {};                    % no scores without a table (and no correlations: the default)
end
