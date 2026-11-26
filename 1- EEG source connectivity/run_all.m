function run_all(S)
%RUN_ALL  Stage 1: source connectivity of every recording.
%   run_all() or run('1- EEG source connectivity/run_all.m') uses
%   pipeline_settings(); run_all(S) uses the settings S (another dataset:
%   run_all(settings_mystudy())). A variable S in the workspace is not used.
% Lists the subjects, then runs run_pipeline on each:
% - settings from pipeline_settings.m or the argument S (a function, so
%   that no S left in the workspace is read), paths relative to the
%   pipeline;
% - toolboxes added by setup_toolboxes.m (FieldTrip, Brainstorm, ...);
% - recordings run in parallel when the Parallel Computing Toolbox is present;
% - a recording whose outputs already exist is skipped (delete them to redo);
%   outputs made with other settings stop the run before anything is
%   computed, with the settings that differ (one results folder per
%   configuration), unless S.replace_outputs = true replaces them;
% - a recording that fails is reported and the others go on; the summary
%   of every recording (rate, duration, channels, data rank, cuts, windows)
%   is written to results/Connectivity/stage1_summary.csv (the range of the
%   data ranks is printed), the settings and versions
%   to results/logs/provenance_stage1.mat; the recordings that failed, or
%   that have no individual alpha frequency (S.iaf.no_peak = 'exclude'),
%   are counted per group, with a warning when the groups lose different
%   shares (group_counts), in results/Connectivity/stage1_group_counts.csv
%   (only when some are left out) and in the provenance;
% - the head model (S.anatomy, get_anatomy): the shipped ICBM152, another
%   head for every recording, or one head per subject (S.anatomy_individual);
%   recordings without a head stop the run before anything is computed,
%   unless S.anatomy_fallback (they then use the shipped ICBM152, named in
%   the anatomy column of stage1_summary.csv);
% - optional individual bands (edges anchored on each recording's individual
%   alpha frequency, S.bands and S.iaf): the IAF of every recording in
%   results/Connectivity/iaf.csv (also joined to the subject table as the
%   columns IAF, IAF_PAF, ...: a feature and a possible covariate in the statistics);
% - every recording needs its own subject ID (S.id_regexp on its file name):
%   two recordings with the same ID (a BIDS dataset with several sessions
%   and the default '^([^_]+)', which gives sub-01 for each session; or
%   GROUP_001_eo.set, which gives GROUP for every recording of the group)
%   stop the run before anything is computed (not later, in the states),
%   with the fix: an S.id_regexp that keeps the session, or one session per
%   run; for GROUP_001, '^([^_]+_[^_]+)' (the error suggests a pattern
%   that gives every recording its own ID, tried on the file names).

stage_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(stage_dir));
if nargin < 1, S = []; end
S = setup_toolboxes(stage_settings(S, 'run_all'));

data_path = S.data;                       % 'path' would shadow MATLAB's path()
path_to_save = fullfile(S.results, 'Connectivity');
if ~isfolder(path_to_save), mkdir(path_to_save); end
if ~isfolder(fullfile(S.results, 'logs')), mkdir(fullfile(S.results, 'logs')); end

% get all subjects in directory
subs = get_subs(data_path, S.file_pattern);
nb_subs = length(subs);
fprintf('Stage 1: %d recordings in %s\n', nb_subs, data_path);
check_ids(S, subs);

% head models: every recording's, before anything runs (get_anatomy)
if ~S.anatomy_individual
    heads = {get_anatomy(S)};
else
    heads = cell(1, nb_subs);
    problems = strings(0, 1);
    for s = 1:nb_subs
        [heads{s}, problems(end + 1)] = get_anatomy(S, subs{s}); %#ok<AGROW>
    end
    problems = problems(strlength(problems) > 0);
    if ~isempty(problems)
        error('run_all:anatomy', ['%d of %d recordings without a head model (S.anatomy = %s):\n  %s\n' ...
            'Make them with tools/make_anatomy.m, or set S.anatomy_fallback = true to use the shipped ICBM152 ' ...
            'for these subjects'], numel(problems), nb_subs, S.anatomy, strjoin(problems, '\n  '));
    end
    fallback = cellfun(@(A) A.fallback, heads);
    if any(fallback)
        warning('run_all:anatomy_fallback', '%d of %d recordings use the shipped ICBM152 (no folder in %s): %s', ...
            nnz(fallback), nb_subs, S.anatomy, strjoin(subs(fallback), ', '));
    end
    [~, first] = unique(cellfun(@(A) A.dir, heads, 'UniformOutput', false), 'stable');
    heads = heads(first);
end
if ~heads{1}.shipped || numel(heads) > 1
    fprintf('Head models: %d (%s)\n', numel(heads), strjoin(cellfun(@(A) A.name, heads, 'UniformOutput', false), ', '));
end

% leadfields: loaded (or computed, for a new cap or head) once here, not
% by every parallel worker at the same time
for h = 1:numel(heads)
    for m = 1:numel(S.montages)
        for a = 1:numel(S.atlases)
            [~, LF] = get_ftHeadmodel_and_ftLeadfield(S.montages{m}, S.atlases{a}, S, heads{h});
            symorth_check(S, LF, S.montages{m}, S.atlases{a}, heads{h});
        end
    end
end

% outputs made with other settings: kept, the run stops (guard_outputs)
guard_stage1(S, subs, path_to_save);

% loop over all subjects in directory
t0 = tic;
qc = cell(nb_subs, 1);
use_pool = S.parallel && nb_subs > 12 && ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox');   % a pool takes about a minute to start
if use_pool
    n_workers = stage1_workers(S, nb_subs);
    use_pool = n_workers > 1;
end
if use_pool
    if isempty(gcp('nocreate')), parpool('Processes', n_workers); end
    parfor (s = 1:nb_subs, n_workers)
        qc{s} = run_pipeline(subs{s}, data_path, path_to_save, S);
    end
else
    for s = 1:nb_subs
        qc{s} = run_pipeline(subs{s}, data_path, path_to_save, S);
    end
end
qc = struct2table(vertcat(qc{:}), 'AsArray', true);
writetable(qc, fullfile(path_to_save, 'stage1_summary.csv'));
ok = ~isnan(qc.data_rank);
if any(ok)              % independent signals in the channels used (run_pipeline: data_rank)
    fprintf('Data rank %d-%d (median %g) of %d-%d channels; below S.min_channels (%d): %d (stage1_summary.csv)\n', ...
        min(qc.data_rank(ok)), max(qc.data_rank(ok)), median(qc.data_rank(ok)), min(qc.n_channels(ok)), ...
        max(qc.n_channels(ok)), S.min_channels, nnz(qc.data_rank(ok) < S.min_channels));
end
counts = table();      % recordings left out per group (group_counts): stage1_group_counts.csv, provenance
if S.iaf_used          % individual alpha frequencies (bands anchored on them): iaf.csv, by subject ID
    [~, stems] = cellfun(@fileparts, cellstr(qc.file), 'UniformOutput', false);
    I = table(string(stems), subject_ids(S, stems), qc.iaf, qc.iaf_paf, qc.iaf_cog, qc.iaf_irasa, ...
        qc.iaf_specparam, qc.iaf_channels, string(qc.iaf_source), string(qc.iaf_flag), ...
        'VariableNames', {'recording', 'ID', 'IAF', 'IAF_PAF', 'IAF_CoG', 'IAF_IRASA', 'IAF_specparam', ...
        'IAF_channels', 'IAF_source', 'IAF_flag'});
    writetable(I, fullfile(path_to_save, 'iaf.csv'));
    fprintf('Individual alpha frequency: %d of %d recordings (%.2f-%.2f Hz); iaf.csv\n', nnz(~isnan(I.IAF)), ...
        height(I), min(I.IAF), max(I.IAF));
    if strcmp(S.iaf.no_peak, 'exclude')              % left out of the anchored bands: per group
        [~, counts] = group_counts(S, stems, isnan(I.IAF) & ~startsWith(qc.status, "failed"), ...
            'No individual alpha frequency (left out of the bands anchored on it, S.iaf.no_peak = ''exclude'')');
    end
end
failed = qc.file(startsWith(qc.status, "failed"));
if ~isempty(failed)                                 % who is lost, per group
    [~, stems_all] = cellfun(@fileparts, cellstr(qc.file), 'UniformOutput', false);
    [~, c] = group_counts(S, stems_all, startsWith(qc.status, "failed"), 'Recordings that failed (no outputs)');
    counts = [counts; c];
end
f_counts = fullfile(path_to_save, 'stage1_group_counts.csv');
if height(counts), writetable(counts, f_counts); elseif isfile(f_counts), delete(f_counts); end
provenance = struct('stage', 1, 'date', char(datetime('now')), 'settings', S, 'summary', qc, ...
    'group_counts', counts);
save(fullfile(S.results, 'logs', 'provenance_stage1.mat'), 'provenance');
if ismember('measures_nan', qc.Properties.VariableNames)   % measures left NaN (e.g. the symmetric
    mn = split(strjoin(string(qc.measures_nan(strlength(string(qc.measures_nan)) > 0)), ' '));   % orthogonalisation
    mn = mn(strlength(mn) > 0);                                  % when a recording's rank is below the regions)
    for m = unique(mn)'
        warning('run_all:measures_nan', '%s is NaN in %d of %d recordings (stage1_summary.csv, measures_nan)', ...
            m, nnz(arrayfun(@(x) any(split(x) == m), string(qc.measures_nan))), height(qc));
    end
end
fprintf('Stage 1 finished in %.1f min; outputs in %s\n', toc(t0) / 60, path_to_save);
if ~isempty(failed)
    warning('run_all:failed', '%d recording(s) failed: %s (see stage1_summary.csv)', numel(failed), strjoin(failed, ', '));
end

function symorth_check(S, LF, montage, atlas, head)
% the symmetric orthogonalisation (aec_symorth, plv_symorth) needs as many
% independent signals as regions: with fewer channels than regions + 1 (the
% average reference removes one dimension) it is NaN in every recording,
% so the run stops before anything is computed
sym = intersect(S.conn, {'aec_symorth', 'plv_symorth'});
if isempty(sym) || ~isstruct(LF) || ~isfield(LF, 'label'), return; end
n_ch = numel(LF.label);
if ~isempty(S.channel_subset), n_ch = min(n_ch, numel(S.channel_subset)); end
n_reg = numel(get_atlas(atlas, head));
if n_ch - 1 < n_reg
    error('run_all:symorth', ['%s: the symmetric orthogonalisation needs at least as many independent signals ' ...
        'as regions, but the cap %s has %d channels (data rank at most %d after the average reference) and ' ...
        'the atlas %s %d regions: it would be NaN in every recording. Remove %s from S.conn, or use an ' ...
        'atlas with fewer regions'], strjoin(sym, ', '), montage, n_ch, n_ch - 1, atlas, n_reg, strjoin(sym, ', '));
end

function guard_stage1(S, subs, path_to_save)
% outputs of stage 1 that were made with other settings (stored with each
% output: info.settings, and its head, info.anatomy) are not replaced: the
% run stops before anything is computed and names the settings that
% differ (guard_outputs), unless S.replace_outputs. Outputs of the same
% settings made by other code or toolboxes, or from a changed recording,
% are recomputed as before, and so are outputs of an earlier version
% without stored settings whose key differs, with a warning (their
% settings cannot be compared). An output whose key is accepted
% (settings_key: the same settings, or code listed as equivalent) is up
% to date whatever its stored settings say (a setting that shapes nothing
% in this run); only its head is compared. A run with windows also looks
% at the static_cmats_*.mat that a static-only run leaves
prefixes = {'static_cmats'};
if S.dynamic, prefixes = {'cmats', 'static_cmats'}; end
[~, stems] = cellfun(@fileparts, subs, 'UniformOutput', false);
found = {};
unknown = 0;
old = [];
new = [];
for m = 1:numel(S.montages)
    for a = 1:numel(S.atlases)
        S_ma = setfield(setfield(S, 'montages', S.montages(m)), 'atlases', S.atlases(a)); %#ok<SFLD>
        tag_ma = [file_tag(S.montages{m}) '_' file_tag(S.atlases{a})];
        heads = cell(1, numel(stems));             % each recording's head (its key), when needed
        looked = false(1, numel(stems));           % (looked up once: the shipped head's key is '')
        for iv = 1:numel(S.inv)
            for b = 1:numel(S.bands)
                [~, ~, keys, V] = settings_key(S_ma, '', S.inv{iv}, S.bands(b).name);
                for s = 1:numel(stems)
                    for p = 1:numel(prefixes)
                        f = fullfile(path_to_save, 'cmats', stems{s}, sprintf('%s_%s_%s_%s.mat', prefixes{p}, ...
                            S.inv{iv}, tag_ma, S.bands(b).name));
                        if ~isfile(f), continue; end
                        try
                            w = load(f, 'info');
                        catch
                            continue                % unreadable: recomputed
                        end
                        if ~isfield(w.info, 'settings')
                            if ~(isfield(w.info, 'settings_key') && any(strcmp(w.info.settings_key, keys)))
                                unknown = unknown + 1;   % an earlier version's: no settings to compare
                            end
                            continue
                        end
                        Vo = w.info.settings;
                        Vn = V;
                        if isfield(w.info, 'settings_key') && any(strcmp(w.info.settings_key, keys))
                            Vo = V;                 % up to date (its key is accepted): only its head is compared
                        end
                        if isfield(w.info, 'anatomy') && isfield(w.info.anatomy, 'key')   % the head
                            if ~looked(s), [heads, looked] = head_keys(S_ma, subs, s, heads, looked); end
                            Vo.head = w.info.anatomy.key;
                            Vn.head = heads{s};
                        end
                        if ~isempty(settings_changes(Vo, Vn))
                            found{end + 1} = f; %#ok<AGROW>
                            if isempty(old), old = Vo; new = Vn; end
                        end
                    end
                end
            end
        end
    end
end
if unknown
    warning('run_all:no_stored_settings', ['%d output(s) in %s were made by an earlier version, which ' ...
        'stored no settings, and are not up to date: they are recomputed. If they were made with other ' ...
        'settings and are to be kept, stop now and give this run another results folder (S.results)'], ...
        unknown, path_to_save);
end
if isempty(found), return; end
where = sprintf('%s (%d output(s), e.g. %s)', path_to_save, numel(found), found{1});
guard_outputs(S, where, old, new, ['Write these settings to another results folder (S.results): ' ...
    'one folder per configuration of stage 1.']);

function [heads, looked] = head_keys(S, subs, s, heads, looked)
% the key of the head of recording s (get_anatomy: '' for the shipped
% ICBM152); one head for everyone unless S.anatomy_individual (then looked
% up for every recording, else once for all)
if isfield(S, 'anatomy_individual') && S.anatomy_individual
    [A, problem] = get_anatomy(S, subs{s});
    heads{s} = '';
    if isempty(problem), heads{s} = A.key; end
    looked(s) = true;
else
    A = get_anatomy(S);
    heads(:) = {A.key};
    looked(:) = true;
end

function check_ids(S, subs)
% every recording its own subject ID: the next stages, iaf.csv and the
% subject table identify the recordings by it (get_subject_groups)
[~, stems] = cellfun(@fileparts, subs, 'UniformOutput', false);
ids = subject_ids(S, stems);
[u, ~, j] = unique(ids);
twice = find(accumarray(j(:), 1) > 1);
if isempty(twice), return; end
list = arrayfun(@(k) sprintf('%s (%s)', u(k), strjoin(string(stems(j == k)), ', ')), twice, 'UniformOutput', false);
hint = '';
for p = {'^(sub-[^_]+_ses-[^_]+)', '^([^_]+_[^_]+)', '^([^_]+_[^_]+_[^_]+)'}   % the first pattern giving
    if strcmp(p{1}, S.id_regexp), continue; end    % every recording its own ID, shown as a suggestion
    Sp = S;  Sp.id_regexp = p{1};
    c = subject_ids(Sp, stems);
    if numel(unique(c)) == numel(c) && ~isequal(c(:), string(stems(:)))
        hint = sprintf(['S.id_regexp = ''%s'' gives every recording its own ID (%s, ...): check that ' ...
            'these are the IDs of the subject table.\n'], p{1}, strjoin(c(1:min(3, end)), ', '));
        break
    end
end
error('run_all:ids', ['%d subject ID(s) given to several recordings by S.id_regexp = ''%s'': %s.\n' ...
    'Each recording needs its own ID. %sIDs with an underscore (GROUP_001_eyes-open.set): ' ...
    'S.id_regexp = ''^([^_]+_[^_]+)''. BIDS data with several sessions: keep the session in the ID, ' ...
    'S.id_regexp = ''^(sub-[^_]+_ses-[^_]+)'' (sub-01_ses-1, ...; the subject table then needs one row per ' ...
    'session), or analyse one session per run (S.file_pattern = ''sub-*/ses-1/eeg/*_eeg.set'')'], ...
    numel(twice), S.id_regexp, strjoin(list, '; '), hint);

function n = stage1_workers(S, nb_subs)
% S.max_workers (at most one per recording), fewer when the free memory
% holds fewer workers: each held up to about 5.5 GB (resident memory
% measured with 60 channels, 300 s at 1000 Hz, 15,002 sources and 68
% regions; README). Unknown free memory: S.max_workers.
per_worker = 5.5 * 2^30;
n = min(S.max_workers, nb_subs);
mem = available_memory();
if isnan(mem), return; end
fit = max(1, floor(0.9 * mem / per_worker));
if fit < n
    fprintf(['Stage 1: %.0f GB of free memory hold about %d workers of 5.5 GB: %d worker(s) instead of %d ' ...
        '(S.max_workers)\n'], mem / 2^30, fit, fit, n);
    n = fit;
end
