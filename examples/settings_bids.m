function S = settings_bids()
%SETTINGS_BIDS Template: a BIDS dataset recorded with a standard cap, one recording per subject, two groups.
%   S = settings_bids(): copy this file, rename it (settings_mystudy.m) and
%   edit the paths, columns, groups and scores. Every field not set here
%   keeps the default of pipeline_settings.m. docs/subject_tables.md
%   (Example 1) explains each setting. The examples of the other designs
%   (two recordings per subject):
%     settings_one_row_per_recording_paired.m  one group at T0 and T1, paired, one row per recording
%     settings_one_row_per_subject_paired.m    one group at T0 and T1, paired, one row per subject
%     settings_no_subject_table.m              one group at T0 and T1, paired, no table
%     settings_group_by_change.m               two groups at T0 and T1, their changes compared
%       addpath('examples');  run_full_pipeline(settings_bids());
S = pipeline_settings();
S.results = '/data/mystudy/derivatives/eegsourcestates';   % outside the code folder

%% Recordings: cleaned files in sub-*/eeg/ folders
S.data          = '/data/mystudy/derivatives/cleaned';
S.file_pattern  = {'sub-*/eeg/*_eeg.set', 'sub-*/eeg/*_eeg.vhdr', 'sub-*/eeg/*_eeg.edf'};
S.id_regexp     = '^(sub-[^_]+)';   % sub-01_task-rest_eeg -> sub-01
S.resample      = 250;              % recordings of different rates: all resampled
S.core_duration = 240;              % the same duration for everyone (the shortest recording)
S.montages      = {'ASA_10-05_343'};   % channels matched by label (10-20, 10-10, 10-05)

%% Bands, measures and states (defaults: alpha 7-13 Hz; PLV, wPLI and orthogonalised AEC; states from wPLI)
% every band is tested and adjusted for: keep the bands of your question
% S.bands = struct('name', {'theta', 'alpha'}, 'fmin', {4, 7}, 'fmax', {7, 13});
% S.individual_bands = true;      % bands anchored on each recording's alpha frequency (S.bands_individual)
% S.state_conn = 'wpli';          % the measure clustered into states

%% Subject table (BIDS participants.tsv) and the tests
S.subs_info     = '/data/mystudy/participants.tsv';
S.id_column     = 'participant_id';
S.group_column  = 'diagnosis';
S.groups        = {'control', 'patient'};
S.comparisons   = struct('name', 'patient - control', 'A', {{'diagnosis', '==', 'patient'}}, ...
    'B', {{'diagnosis', '==', 'control'}});
S.covariates    = {'age', 'sex'};   % text columns (sex) become indicators
S.correlations  = struct('name', 'Symptoms', 'columns', '^PANSS_', ...
    'subjects', {{'diagnosis', '==', 'patient'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
S.n_perm        = 20000;            % the states' feature families x (one comparison + one correlation
                                    % set), and those of the PSD analysis: with the template's 10,000 a
                                    % family could be selected only when hardly any permutation reaches
                                    % it; the first lines of the statistics give the number of families
                                    % and what n_perm allows (about 10 x families / alpha leaves room)
end
