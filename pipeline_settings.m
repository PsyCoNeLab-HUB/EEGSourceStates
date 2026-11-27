function S = pipeline_settings()
%PIPELINE_SETTINGS Paths and parameters shared by the three stages: the template for a study.
%   S = pipeline_settings() returns the default settings. The fields marked
%   EDIT describe a study (recordings, cap, subject table, groups,
%   comparisons, correlations) and must be set for yours; every other value
%   is the validated default. Everything is relative to this folder, so the
%   folder can be moved or shared.
%
%   A study: copy this file or, simpler, write a function that starts from
%   it and changes only what differs (e.g. examples/settings_openneuro.m,
%   a public OpenNeuro dataset), then run the stages with
%       S = setup_toolboxes(settings_mystudy());
%       run_all(S);  compute_modkmeans_states_meta_crit(S);  run_statistics(S);
%   or all three, one after the other: run_full_pipeline(settings_mystudy())
%   (which also runs the PSD analysis after stage 1, S.psd.run).
%   Each stage called without settings (or with run(...)) calls this
%   function; a variable S of the workspace is never used.
%   Static connectivity only (no windows, no states): S.dynamic = false,
%   then run_all(S); run_statistics(S), or run_full_pipeline(S) (the static analyses, section
%   "Static analyses" below; EEGSourceFC is this pipeline set up that way).
%   check_settings.m validates the values and fills defaults; a field it
%   does not know (a misspelled name) stops the run.

S.root      = fileparts(mfilename('fullpath'));
project     = fileparts(S.root);                       % folder holding Datasets/ and Toolboxes/
S.toolboxes = fullfile(project, 'Toolboxes');
S.results   = fullfile(S.root, 'results');             % outputs of every stage (a study: a folder outside the
                                                       % code, one per configuration of stage 1)

%% Recordings (stage 1)
% The recordings must be cleaned before (artefacts removed or corrected, bad
% channels removed or interpolated): the pipeline only takes the average
% reference, leaves flat channels out and cuts the data at boundary events.
S.data          = fullfile(project, 'Datasets');   % EDIT: folder of the recordings
S.file_pattern  = {'*.set', '*.edf', '*.bdf', '*.vhdr'};   % EDIT: one or more patterns; any format FieldTrip
                                        % reads (.set, .edf, .bdf, .vhdr, .fif, .cnt, '*.mff' for EGI's folders,
                                        % ...); a pattern may name subfolders, e.g. 'sub-*/eeg/*_eeg.set' (BIDS)
                                        % or '**/*.vhdr'
S.id_regexp     = '^([^_]+)';           % EDIT: subject ID = first token of the file name without extension
                                        % (sub-01_task-rest_eeg -> sub-01); whole name when it does not match;
                                        % IDs with an underscore (GROUP_001_eyes-open): '^([^_]+_[^_]+)'.
                                        % Each recording needs its own ID (stage 1 stops otherwise): BIDS with
                                        % sessions, '^(sub-[^_]+_ses-[^_]+)' (sub-01_ses-1, one table row per
                                        % session), or one session per run (file_pattern 'sub-*/ses-1/eeg/*.set')
S.srate         = [];           % expected sampling rate (checked), e.g. 512; [] accepts any rate
S.resample      = [];           % Hz: resample every recording (e.g. 256); [] keeps the rate
S.core_start    = 0;            % s: start of the analysed segment
S.core_duration = [];           % s analysed (e.g. 180: the first 3 minutes); [] = whole recording
S.edge_trim     = 1;            % s discarded at both ends of each continuous piece after filtering
S.filter_transition = 'window';  % band-pass transition width: 'window' (the narrowest whose filter keeps
                                % 99% of its energy within S.filter_span windows of the band), 'eeglab'
                                % (25% of the lower edge), 'brainstorm' (0.5-1 Hz) or a width in Hz
S.filter_span   = 2;            % 'window' rule: windows a filter may spread over; 2 separates neighbouring
                                % bands much better than 1 (docs/settings.md, Filters)
S.boundary_events = {'boundary', 'New Segment'};  % events marking a discontinuity (EEGLAB rejections, BrainVision pauses)
S.bad_events    = {'bad*'};     % events marking bad data, removed over their duration (case ignored, * = any
                                % text): MNE's BAD_ annotations in EEGLAB/EDF+/BrainVision files, BrainVision
                                % 'Bad Interval'; {} = none. FIF annotations are not read (get_eeg_data)
S.min_segment   = 4;            % s: continuous pieces shorter than this (after trimming) are dropped

%% Montage, head model, atlas, inverse (stage 1)
% Montage = electrode positions on the ICBM152 head with a leadfield in inputs/:
%   'ASA_10-05_343'  any cap with 10-20 / 10-10 / 10-05 labels (Fp1, AFz, T7 or T3, ...):
%                    the channels of each recording are matched by label
%   'EEGLAB_61'      a 61-channel ANT Waveguard cap (EEGLAB channel file; positions corrected:
%                    docs/anatomy.md)
%   a file           Brainstorm channel_*.mat or CSV (label,x,y,z in m, ICBM152): the
%                    leadfield is computed once with OpenMEEG (see README)
% Validated with 60-61 channels; fewer than 32 give a warning (68 regions from
% so few channels have not been validated), fewer than S.min_channels stop.
S.montages      = {'ASA_10-05_343'};   % EDIT if the cap has no standard labels
S.channel_subset = {};          % labels to keep, e.g. a 32- or 19-channel subset; {} = all
S.min_channels  = 16;           % fewer matched channels stops the run
S.drop_flat_channels = true;    % channels with (near) zero variance are left out (stage1_summary.csv)
S.atlases       = {'Desikan_Killiany_68'};   % or a Brainstorm scout file on tess_cortex_pial_low, or an atlas
                                % of the cortex by name: 'Destrieux', 'DKT', 'Schaefer_100_17net', ...
S.anatomy       = '';           % head model: '' = the shipped ICBM152 (inputs/); a folder made by
                                % tools/make_anatomy.m (Brainstorm) = another head for every recording
                                % (a template: 'Colin27_2016', ...), or one folder per subject (below)
S.anatomy_individual = false;   % true: the folder <S.anatomy>/<subject ID> of each recording (individual
                                % heads from T1 MRIs, CAT12); the atlases are then given by name
S.anatomy_fallback = false;     % true: subjects without a folder use the shipped ICBM152 (stage1_summary.csv,
                                % column anatomy); false: they stop the run
S.inv           = {'eloreta'};  % 'eloreta' (FieldTrip), 'lcmv' (FieldTrip), 'wmne' (+wmne)
S.orientation   = 'normal';     % sources along the cortical normal (one signed filter each); 'free': three
                                % orientations per source and one principal component per region
                                % (S.scout_function = 'pca'; needs a leadfield with three orientations:
                                % EEGLAB_61, or a cap built with --free)
S.scout_function = 'mean';      % each region's signal from its sources (Brainstorm's scout functions):
                                % 'mean' (sign-flipped mean), 'pca' (first principal component);
                                % also 'max', 'power', 'rms' (not linear; power and RMS have no phase).
                                % Each holds leakage from other regions; with 'mean' or 'pca', stage 2's
                                % region_point_spread.csv says how much
S.eloreta_lambda = 0.05;        % FieldTrip default; relative (5% of the mean eigenvalue it inverts)
S.lcmv_lambda   = '5%';
S.lcmv_kappa    = [];           % LCMV: [] = FieldTrip's rule (the regularised covariance inverted whole);
                                % 'rank' = only its components within the data rank (as MNE-Python's
                                % beamformers); or a number of components. With fixed orientations it
                                % changes each source's scale only, so the connectivity hardly changes
                                % (get_inverse_solution)
S.wmne          = struct('weightExp', 0.5, 'weightLimit', 10, 'SNR', 3);   % lower SNR = stronger regularisation

%% Connectivity (stage 1)
S.bands         = struct('name', {'alpha'}, 'fmin', {7}, 'fmax', {13});
% (7-13 Hz: a slower alpha, as in drowsiness or in some clinical groups, stays in the band)
% every band (stages 3 and 4 run on each; uncomment to use; theta ends where alpha starts):
% S.bands       = struct('name', {'delta', 'theta', 'alpha', 'beta1', 'beta2', 'gamma'}, ...
%                        'fmin', {1, 4, 7, 13, 20, 30}, 'fmax', {4, 7, 13, 20, 30, 45});
%% Individual bands (optional): ON/OFF HERE
% false: the fixed bands of S.bands above. true: S.bands_individual is used
% instead: bands whose edges are anchored on each recording's individual
% alpha frequency (IAF, estimated in stage 1 with the settings S.iaf).
% An edge is a number (Hz) or 'iaf', 'iaf+2', 'iaf-6', 'iaf+bins',
% 'iaf-bins' (band_edges.m); the set below gives the classical bands when
% IAF = 10 Hz (docs/individual_alpha_frequency.md).
S.individual_bands = false;
S.bands_individual = struct('name', {'delta_iaf', 'theta_iaf', 'alpha_iaf', 'beta1_iaf', 'beta2', 'gamma'}, ...
    'fmin', {1, 'iaf-6', 'iaf-bins', 'iaf+bins', 20, 30}, ...
    'fmax', {'iaf-6', 'iaf-bins', 'iaf+bins', 20, 30, 45});
S.iaf = struct( ...                % individual alpha frequency, used only by anchored bands
    'bins', 2, 'bin_hz', 1, ...    % alpha band = IAF +/- bins x bin_hz (IAF 9 Hz -> 7-11 Hz)
    'measure', 'paf', ...          % IAF used: restingIAF's peak ('paf') or centre of gravity ('cog')
    'no_peak', 'exclude', ...      % no IAF: 'exclude' (anchored bands not computed) or 'cog'
    'channels', {{'O1', 'Oz', 'O2', 'PO3', 'POz', 'PO4', 'PO7', 'PO8', 'P3', 'Pz', 'P4'}}, ...
    'search', [7 13], 'cmin', 3, 'sgf_frame', 11, 'sgf_order', 5, ...   % restingIAF's defaults
    'checks', {{'irasa', 'specparam'}}, ...   % FieldTrip checks, reported in stage1_summary.csv
    'max_disagreement', 0.5, ...   % Hz: an IAF further from a check's peak is flagged (kept)
    'edge_check', true);           % a 'peak' on the flank of beta or theta at the search range's
                                   % edge (no IRASA maximum inside the range) is not taken as the IAF
S.window_cycles = 6;            % windows of the phase measures: 6 cycles of the band centre (band dependent) ...
S.window_length = [];           % ... or a fixed length in s for every band
S.window_overlap = 0.5;         % overlap of the phase windows: 50%
S.aec_window    = 6;            % s, AEC windows (O'Neill et al. 2017) ...
S.aec_step      = 0.5;          % s, ... every 0.5 s
S.aec_orth_regression = 'recording';   % aec_orth's leakage regression for its windows: over the recording, or
                                % 'window' (each window's own, as ROInets' orthogonalisation of the window: less leakage left)
S.measure_windows = struct();   % windows of one measure instead of the common ones above, e.g.
                                % struct('wpli', struct('window_length', 2), 'aec_orth', struct('aec_window', 10, 'aec_step', 1));
                                % phase measures: window_cycles, window_length, window_overlap; AEC: aec_window, aec_step
                                % (the band-pass filter's 'window' rule keeps the common windows)
S.dwpli_epoch_cycles = 6;       % dwPLI's epochs (its trials): 6 cycles of the band centre ...
S.dwpli_epoch_length = [];      % ... or a fixed length in s for every band
                                % dwPLI's windows are its own (at least 10 epochs each): 60 cycles of the
                                % band centre every 30 cycles (10 epochs of 6 cycles: 6 s in alpha; 10
                                % epochs when 60 cycles hold fewer), or S.measure_windows.dwpli
S.conn          = {'plv', 'wpli', 'aec_orth'};   % order of cmats{}; 'aec_orth': AEC after pairwise
%   orthogonalisation (zero-lag leakage removed); also available: 'aec' (plain AEC, like 'plv'
%   dominated by leakage between neighbouring regions: a warning when tested), 'pli', 'ciplv'
%   (corrected imaginary PLV),
%   'aec_symorth', 'plv_symorth' (symmetric orthogonalisation; needs fewer ROIs than channels),
%   'dwpli' (debiased wPLI of Vinck et al. 2011, by FieldTrip, epochs as trials; estimates the
%   squared wPLI, can be negative)
S.dynamic       = true;         % windows and brain network states (stages 1 to 4); false: static only,
                                % one matrix per measure (S.static_matrices below; no states, no stage 3; stage 4
                                % runs the static analyses below, in results/Statistics/<S.run_name or main>/)
S.save_scouts   = true;
S.parallel      = true;         % parfor over recordings / numbers of states when the
S.max_workers   = 8;            % Parallel Computing Toolbox is present
S.run_name      = '';           % name of the run folder of the states and statistics (stages 3 and 4,
                                % results/Connectivity/BNS analysis/<run_name>/) and of the PSD folder
                                % (results/PSD/<run_name>/); '' = named from the settings of the states
S.analysis_name = '';           % a variant of the statistics (stages 2 and 4) on the same matrices and
                                % states, e.g. other covariates: written next to the main one
                                % (Analysis_<analysis_name>/, PSD/<run>_<analysis_name>/); '' = none
S.replace_outputs = false;      % outputs made with other settings in the same folders stop the run, with the
                                % settings that differ (one S.results per configuration of stage 1);
                                % true = replace them
S.stop_on_error = false;        % false: a recording that fails is named in stage1_summary.csv (and counted
                                % per group) and the others go on; a step of stages 2 and 4 that fails is
                                % named in failures.csv; true = stop at the first error

%% Subjects and groups (stages 3 and 4)
S.subs_info     = fullfile(S.data, 'participants.tsv');   % EDIT: subject table, .csv, .tsv or .xlsx
S.id_column     = 'participant_id';  % EDIT: column of the subject IDs (as S.id_regexp gives them)
S.group_column  = 'group';      % EDIT: column of the groups; '' = group from the start of the subject ID
S.groups        = {'control', 'patient'};   % EDIT: values of that column (as text, e.g. {'1', '2'};
                                % case ignored), reference group first
S.group_files   = {};           % suffix of the per-group files of stage 3 (file names only; tables and
                                % figures name the groups by S.groups); {} = 'ctrl', 'psych' for two
                                % groups, whatever they are, the group names otherwise
S.id_fields     = '';           % columns read from the file names, as named tokens of a regular expression,
                                % e.g. '(?<subject>sub-\d+)_ses-(?<time>T\d)' gives the columns subject and
                                % time (all-number tokens become numbers), added to the table (those it
                                % lacks); with S.subs_info = '' they make the table: no subject table needed
                                % (the groups from the start of the IDs, or from a token named
                                % S.group_column; S.groups = {} puts every recording in one group)
S.table_id_field = '';          % '' = one row per recording; a token of S.id_fields (e.g. 'subject'):
                                % one row per subject, S.id_column holding the subjects, each recording
                                % taking its subject's row (docs/subject_tables.md: examples)
S.wide_by       = '';           % a token of S.id_fields (e.g. 'time'): columns "X T0", "X T1" give X,
                                % each recording's own value (the columns are kept); '' = none
S.exchangeability_blocks = '';  % column of the blocks (site, dataset) within which the recordings are
                                % permuted, each group x block with its own variance (PALM's -eb, -vg);
                                % '' = none

%% Brain network states (stage 3)
S.state_conn    = 'wpli';       % measure clustered
S.NCs           = 3:7;          % numbers of states tested
S.k_selection   = 'stability';  % number of states: the largest as reproducible as the best across split-halves of the
                                % recordings (median ARI, within 0.02); below 0.6 none is stable: the most
                                % reproducible, with a warning; 'median_vote' (median of the
                                % 10 criteria's optima) or 'meta_criterion' (the IQM^2/IQR meta-criterion):
                                % check that they do not follow the range of k tested (k_criteria_*.csv)
S.k_rule        = 'tolerance';  % with 'stability': 'tolerance' (above) or 'null_excess': the fewest states whose
                                % split-half stability beats every null of the continuum test (no clusters) at that
                                % k, compared at the continuum test's sample size (S.continuum_test.n_null >= 19)
S.stability     = struct('splits', 20, 'reps', 50);   % split-halves (stratified by group) and restarts per half
S.k_alternatives = 0.1;         % stage 3 flags (warning, k_criteria_*.csv) the other numbers of states whose
                                % stability is within 0.1 of the best: solutions worth analysing too (0 = no flag)
S.k_fixed       = [];           % [] = the number chosen by S.k_selection; a number in S.NCs = analyse that one
                                % (e.g. a flagged alternative): own run folder, cached clustering and stability reused
S.fit_windows   = 'all';        % windows the states are fitted on: 'all', or 'equal' (as many of each recording as
                                % the shortest has, drawn at random, seeded: every recording weighs the same
                                % in the maps; all windows labelled after) or a number per recording
S.reps          = 200;          % modkmeans restarts
S.max_iterations = 1000;
S.clustering    = 'modkmeans';  % how windows are grouped into states: 'modkmeans' (polarity ignored),
                                % 'kmeans_correlation' (centred, signed); others can be
                                % added (ICA, NNMF, HMM...): fun/Clustering/clustering_method.m
S.clustering_engine = 'fast';   % 'fast': the method's algorithm and labels with one matrix product per
                                % iteration (fun/Clustering); 'toolbox': modkmeans or MATLAB's kmeans
S.null_test     = struct('n_surrogates', 19, 'reps', 20);   % the states against 19 phase-
                                % randomised datasets: test of the mean fit, p >= 0.05, with its excess over
                                % the surrogates, the number to read (19 is the minimum for p = 0.05; 99 gives
                                % p down to 0.01 in five times the time; 0 = no test); needs save_scouts
S.continuum_test = struct('n_null', 19, 'nulls', {{'recording', 'pooled'}}, ...   % clusters or a
    'n_windows', 20000, 'reps', 20, 'splits', 10, 'stab_reps', 5);   % continuum? 20,000 windows
                                % against 19 Gaussian-copula datasets of the same windows without clusters
                                % ('recording': each recording's mean pattern kept; 'pooled': one copula),
                                % clustered alike (reps restarts, stability over splits x stab_reps);
                                % warning when the states are no more than a partition of a continuum;
                                % 0 = no test (does not change the states or their features)
S.minTime       = 5;            % smoothing: segments of up to 5 windows are rejected
S.minTime_s     = [];           % ... or up to this many seconds (band independent)
S.minTime_dwpli = 0;            % ... with dwPLI states (S.state_conn = 'dwpli'), in its windows (60
                                % cycles) instead: 0 = no smoothing, each window already spans 10 epochs
                                % (the smoothed labels, then the raw ones, are not tested a second time)
S.state_matrix  = 'windows';    % each recording's matrix of a state, for the states' graph and network
                                % features (their Mean* values): 'windows' = the mean of the state's windows
                                % (their values averaged); 'pooled' = one estimate over all the samples of
                                % the state's windows, which removes most of the upward bias of short
                                % windows for phase measures (wpli, plv, pli, ciplv; docs/static_mode.md);
                                % needs save_scouts. The SDs and CVs are the windows' spread either way
S.energy_entropy = false;       % energy and entropy of the state activations (needs signal_entropy
                                % of the NMF_neurodevelopment toolbox); off by default
S.network_table = fullfile(S.root, '4- Analysis', 'DK68_networks.csv');   % per atlas; '' = none
S.language_file = '';           % language-network features: core and extended lists for DK-68,
                                % fullfile(S.root, '4- Analysis', 'DK_atlas_and_core_and_extended_language_networks_EXTENDED_LISTS.xlsx');
                                % '' = none
S.seed          = 20261015;     % every random step

%% Statistics (stage 4)
S.statistical_analysis = true;  % false: features only, in the statistics (stage 4) and the PSD analysis
                                % (stage 2): every family's features written (features_<family>.csv;
                                % static: features_<matrix>.csv; PSD: values_*.csv), with the descriptive
                                % outputs, and nothing tested (no comparison, correlation, NBS or adjustment
                                % over families); the subject table still gives the groups. With
                                % S.analysis_name, next to the main statistics
S.n_perm        = 10000;        % smallest p 1/(n_perm + 1): a family can be selected only when it is at
                                % most S.alpha / families (stage 4 says how many it has, at its end)
S.alpha         = 0.05;
S.label_sets    = {'raw', 'smoothed'};   % state labels analysed
% Group comparisons: subjects of A vs subjects of B, each defined by
% conditions on the subject table {column, operator, value; ...} (all must hold).
% EDIT the comparisons, covariates and correlations.
S.comparisons   = struct('name', {'patient - control'}, ...
    'A', {{'group', '==', 'patient'}}, 'B', {{'group', '==', 'control'}});
%   a subgroup is a further condition, e.g. medicated patients against controls:
%   'medicated - control': A = {'group','==','patient'; 'dose','>',0}, B = {'group','==','control'}
%   paired (two recordings of each subject, e.g. sessions): pair_by names the
%   column of the subject, A and B the two recordings; the differences A - B
%   are tested by sign flips (exact; every sign pattern with few subjects),
%   g_av and d_z as effect sizes; S.covariates do not apply, the comparison's
%   own .covariates do (none by default; one that changes between the two
%   recordings enters as its change):
%     struct('name', 'T1 - T0', 'A', {{'time','==','T1'}}, 'B', {{'time','==','T0'}}, 'pair_by', 'subject')
%   group x change: each subject's change from change{2} to change{1}, compared
%   between the subjects of A and of B (with S.covariates):
%     struct('name', 'patient - control', 'A', {{'group','==','patient'}}, 'B', {{'group','==','control'}}, ...
%         'pair_by', 'subject', 'change', {{{'time','==','T1'}, {'time','==','T0'}}})
%   (comparisons of different kinds in one struct array: give every one the
%   fields pair_by, change and covariates, '' or {} where unused)
S.covariates    = {'age'};      % group comparisons: ANCOVA with these covariates (columns of the table;
                                % text columns become indicators); {} = Welch t. Per comparison, one
                                % missing in a group, constant, collinear, or of a single value in one
                                % group that the other group (almost) never has (a dose of 0 in every
                                % control) is left out, with a warning; a measure is never a covariate of itself
S.categorical_covariates = {};  % numeric covariates that code categories (e.g. a site coded 1, 2, 3):
                                % indicators, one per value but the smallest, instead of one straight line
S.group_test    = 'permutation';   % null of every group comparison (the feature families, the PSD
                                % clusters, the NBS): 'permutation' (Freedman-Lane: exact when the groups'
                                % values differ only in their mean, skewed or not; above alpha when a group is
                                % more variable, most in the NBS) or 'sign_flip' (the residuals of the model
                                % without the group times random signs, one per recording and draw: PALM's
                                % -ise; near alpha when the groups differ in spread if the values are
                                % symmetric, above it when they are skewed; docs/validation.md)
% Correlations of every feature with clinical scores, in the subjects
% selected, with covariates partialled out of feature and score. None by
% default; for example, every column whose name starts with PANSS_, in the
% patients, with age partialled out:
%   S.correlations = struct('name', 'Symptoms', 'columns', '^PANSS_', ...
%       'subjects', {{'group', '==', 'patient'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
%   (zero_as_missing: 0 is a valid score unless set to true)
S.correlations  = struct('name', {}, 'columns', {}, 'subjects', {}, 'covariates', {}, 'zero_as_missing', {});
S.correlation_type = 'pearson'; % 'pearson', or 'spearman' (feature, score and covariates ranked: for skewed
                                % scores, where a few subjects would drive r); the slope over its HC3
                                % standard error is tested either way (perm_partial_corr_maxT)
S.correlation_test = 'wild_bootstrap';   % its null: 'wild_bootstrap' (restricted, Rademacher signs,
                                % S.n_perm draws: near alpha from 20 subjects, also when the spread of a
                                % feature changes with the score), or 'permutation' (exact when feature and
                                % score are independent, but above alpha below about 100 subjects when the
                                % spread changes with the score)
% Extra covariate sets: each re-runs a set of correlations with more
% covariates, e.g. the symptoms adjusted for medication:
%   S.covariate_sets = struct('name', 'Symptoms, dose adjusted', 'correlations', 'Symptoms', ...
%       'covariates', {{'age', 'dose'}}, 'columns', '');   % columns: '' = all of the set, or a regexp
% A covariate that is not a column of the table stops the run (check_subject_table).
S.covariate_sets = struct('name', {}, 'correlations', {}, 'covariates', {}, 'columns', {});
% Static analyses (static_analysis.m): one connectivity matrix per recording (window mean or whole recording)
S.static_measures = {};         % measures analysed; {} = S.state_conn (static only: every measure of S.conn)
S.static_matrices = {'full'};   % 'full': each measure over the whole recording ({} = the same);
                                % 'window_mean': the mean of the windows above (biased upwards for phase
                                % measures, and follows band power: docs/static_mode.md); both:
                                % {'full', 'window_mean'} (static only: stage 1 then computes the windows
                                % for their mean, without saving them)
S.static_families = {'global'}; % feature families tested: 'global' (Strength, ClustCoeff, CPL: graph
                                % metrics), 'networks' (mean connectivity inside each network and
                                % between each pair, S.network_table), 'regions' (node strength of every region),
                                % 'power' (log10 band power, all regions and each network)
S.nbs           = struct('thresh', 3.1, 'perms', 5000, 'size', 'extent');   % network-based statistic of the
                                % static edges, per comparison (Zalesky et al. 2010), with edge tables and figures
S.enrichment    = struct('n_perm', 10000);   % which networks concentrate an edge difference (NBS folder),
                                % against random and spatially rotated (spin) network labels
S.network_tests = struct('n_perm', 10000, 'n_boot', 1000, 'min_windows', 10);   % state_network_contrast:
                                % the networks each state strengthens or weakens, over recordings
                                % (a recording counts for a state with at least min_windows windows in it);
                                % n_perm random and spin (rotated) network labels, n_boot resamples
S.figures       = true;         % box and scatter plots of the significant results (drawn for
                                % p_maxT_family <= alpha, kept when significant over the families); the state
                                % figures (plot_state_networks: connectograms and brain views)
S.figures_within_family = true; % with S.figures: the figures of results significant within their family
                                % only (p_maxT_family <= alpha, not significant over the families) moved to
                                % figures/within_family, with a README.txt (exploratory: about alpha x F
                                % families reach it by chance), in the statistics and the PSD analysis;
                                % false: removed
S.state_free    = true;         % stage 4 family 'state_free': the window-to-window variation of
                                % connectivity without states (mean, SD, CV and autocorrelation of each
                                % window's mean connectivity, graph-measure variability, gradient scores of
                                % node strength along back-front, bottom-top and left-right, pooled
                                % principal components): state_free_features.m
S.spectral_profile = true;      % stage 4 family 'spectral', before the others: each recording's alpha
                                % frequency and peak, 1/f background, muscle and eye indices at the scalp
                                % (spectral_profile_features.m; needs restingIAF), joined to the subject
                                % table so that they can be covariates (e.g. S.covariates = {'age', 'alpha_pw_post'};
                                % alpha_pw_post itself is then tested adjusted for age only)
S.window_measures = true;       % stage 4 family 'window_measures': band power (all, back and front regions),
                                % frequency, muscle and eye indices of every clustered window; per recording
                                % their mean and SD, how connectivity follows power, and how much the states
                                % follow them (window_measures.m; needs the region time series, S.save_scouts)
S.surrogate_variability = true; % stage 4 family 'surrogate_variability': the window-to-window SD and CV of
                                % mean connectivity against phase-randomised surrogates with the same spectra
                                % and static coupling (sampling variability only): their ratio, and SD and CV
                                % with the surrogate's as a covariate (surrogate_variability.m; needs S.save_scouts)
S.surrogate_variability_n = 5;  % surrogates per recording (their mean SD; each costs one band-pass and measure;
                                % one is a noisy covariate: a p adjusted for it can change between draws)
S.sequence_features = true;    % stage 4 family 'sequence_<labels>', for each label set: Markov and information
                                % features of each recording's state sequence, computed by stage 3
                                % (extract_sequence_features.m, sequence_measures.m): memory of the state before
                                % the current one, irreversibility, return enrichment and entropy rate of the
                                % switches, non-stationarity over 10 blocks, coverage entropy, each state's
                                % dwell-time CoV against a memoryless dwell, syntax z of words of 3 states (2
                                % switches); entropy, returns and dwell CoV bias-corrected; smoothed labels: no
                                % non-stationarity, dwell CoV above the smoothing's floor (docs/settings.md)
S.sequence_windows = 'shortest'; % windows of each recording they use: the first n of every recording, n the
                                % shortest recording's ('shortest'), a number (shorter recordings: NaN), or
                                % 'all' (then the lengths differ, and so do the entropies and G statistics)
S.sequence_surrogates = 200;    % first-order Markov surrogates of each recording: syntax test, null G,
                                % bias of entropy, returns and dwell CoV
S.reliability   = true;         % stage 4: split-half reliability (odd against even blocks of each recording)
S.reliability_block = 10;       % s: of coverage, occurrence, duration and connectivity variability (state_reliability.m)
                                % and of the static features and edges (static_reliability.m; stage 1 computes
                                % the static matrices of the two halves)
S.duration_checks = true;       % with each label set's tests: the duration difference of every comparison
                                % and state checked by ranks (van Elteren within S.duration_strata), without
                                % outliers (3 IQR beyond the quartiles of their stratum) and beyond coverage
                                % (duration_checks.m: durations_<labels>.csv; not a test family)
S.duration_strata = '';         % subject-table column of the strata of those checks (site, dataset); '' = none

%% PSD analysis (stage 2: run_psd_analysis.m, in "2- PSD analysis")
% Band power of every channel and region, compared between the groups and
% correlated with the scores of the statistics above (S.comparisons,
% S.covariates, S.correlations, S.covariate_sets, S.n_perm, S.alpha), with
% scalp and cortex maps. Its own bands (not S.bands); an edge can be
% anchored on the IAF as in S.bands_individual ('iaf-bins', ...; S.iaf).
% Measures: 'absolute' (log10 band power), 'relative' (% of S.psd.total),
% 'periodic' (log10 power above the 1/f fit), 'aperiodic' (1/f exponent and
% offset of the specparam fit), 'alpha_frequency' (specparam's alpha peak;
% NaN without one; the centre of gravity above the 1/f fit is reported,
% not tested).
S.psd = struct( ...
    'run', true, ...                % run_full_pipeline runs it after stage 1 (run_psd_analysis(S) runs it alone)
    'levels', {{'sensor', 'source'}}, ...   % channels, and regions of S.atlases{1} for every inverse of S.inv
    'bands', struct('name', {'delta', 'theta', 'alpha', 'alpha1', 'alpha2', 'beta', 'beta1', 'beta2'}, ...
                    'fmin', {1, 4, 7, 7, 10, 13, 13, 20}, 'fmax', {4, 7, 13, 10, 13, 30, 20, 30}), ...
    'total', [1 30], ...            % Hz: relative power = % of the power in this range
    'measures', {{'absolute', 'relative', 'periodic', 'aperiodic', 'alpha_frequency'}}, ...
    'segment', 4, 'overlap', 0.5, ...   % Welch: 4 s Hann segments (bins 0.25 Hz apart; main lobe ± 0.5 Hz), 50% overlap
    'freq_range', [1 45], ...       % Hz: the spectra
    'fit_range', [2 40], ...        % Hz: the specparam fit (aperiodic 'fixed', as stage 4's spectral profile)
    'power_line', '50', ...         % the mains: '50', '60' or 'none'; the fit leaves out 1-3 times it +/- 2 Hz
    ...                             % inside fit_range. Narrow lines anywhere are flagged, not removed
    ...                             % (recordings.csv: line_hz, line_ratio; docs/psd.md, "Line noise")
    'region_spectra', 'signal', ... % a region's spectrum: 'signal', the PSD of its signal (stage 1's: the
    ...                             % sign-flipped mean of its sources); 'vertex_mean', the mean of its
    ...                             % sources' PSDs (levels source_<inverse>_vertexmean). Either way
    ...                             % region_power_check.csv compares the two
    'vertex_maps', true, ...        % maps of every source's band power (descriptive, not tested; the
    ...                             % shipped or one common head only)
    'min_r2', [], ...               % [] = every specparam fit used; e.g. 0.8: the exponent, offset, periodic power
    ...                             % and alpha frequency of a channel or region whose fit has a lower R^2 are
    ...                             % left out (NaN; recordings.csv: fit_excluded_<level>)
    'channel_share', 1, ...         % channels: those of every recording (1); e.g. 0.9: also those of at least 90%
    ...                             % of the recordings, NaN in the others (their tests use the recordings that
    ...                             % have them; the cluster test keeps to the channels of every recording)
    'cluster', struct('run', true, 'alpha', 0.05), ...   % cluster test over neighbouring channels and regions
    'n_perm', []);                  % permutations of its statistics ([] = S.n_perm)
                                    % Cluster test: cluster-forming threshold two-sided p < 0.05 of each one's t.
                                    % n_perm: the PSD has many families (levels x measures x bands x comparisons
                                    % and correlation sets), and a family can be selected only when
                                    % 1/(n_perm + 1) <= S.alpha / families: about 10 x families / S.alpha
                                    % leaves room (the first line of its statistics says how many)
end
