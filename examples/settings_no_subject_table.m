function S = settings_no_subject_table(data)
%SETTINGS_NO_SUBJECT_TABLE No subject table: groups, subjects and times from the file names, paired.
%   S = settings_no_subject_table(data): copy this file, rename it
%   (settings_mystudy.m) and edit the paths and the patterns. Every field
%   not set here keeps the default of pipeline_settings.m.
%   docs/subject_tables.md (Example 6) explains each setting. The examples
%   of the other designs:
%     settings_bids.m                          one recording per subject
%     settings_one_row_per_recording.m         one row per recording, not paired
%     settings_one_row_per_recording_paired.m  one row per recording, paired
%     settings_one_row_per_subject.m           one row per subject, not paired
%     settings_one_row_per_subject_paired.m    one row per subject, paired
%   data  folder of the recordings (default /data/mystudy/cleaned), the
%         group (P patient, C control), the subject and the time in each
%         file name:
%           P01_T0_eeg.set  P01_T1_eeg.set  C01_T0_eeg.set  C01_T1_eeg.set  ...
%   Without a table (S.subs_info = '') the table is built from the file
%   names: one row per recording, the columns of S.id_fields (subject,
%   time), and the group from the start of the IDs (S.groups as prefixes).
%   No covariates and no correlations: there are no scores.
%   The analysis: the change from T0 to T1 in every subject, paired by
%   subject (sign flips of the differences). Outputs in results/, next to
%   data.
%       addpath('examples');  run_full_pipeline(settings_no_subject_table('/data/mystudy/cleaned'));
S = pipeline_settings();
if nargin < 1 || isempty(data), data = '/data/mystudy/cleaned'; end
S.results       = fullfile(fileparts(data), 'results');   % outside the code folder

%% Recordings
S.data          = data;
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^([PC]\d+_T\d)';      % recording ID: group, subject and time (P01_T0)

%% No subject table: the columns from the file names
S.subs_info     = '';
S.id_column     = 'ID';
S.id_fields     = '(?<subject>[PC]\d+)_(?<time>T\d)';   % columns subject and time
S.group_column  = 'group';
S.groups        = {'C', 'P'};            % from the start of the IDs, reference group first

%% Comparison
S.comparisons   = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
S.covariates    = {};
S.correlations  = S.correlations([]);    % no scores without a table
end
