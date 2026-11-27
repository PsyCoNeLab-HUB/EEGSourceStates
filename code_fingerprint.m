function [h, code, toolboxes, h_files] = code_fingerprint(S, part)
%CODE_FINGERPRINT Fingerprint of the code behind an output, for cache keys.
%   h = code_fingerprint(S, part) hashes the .m files that shape the output:
%   'stage1'      "1- EEG source connectivity" (with its packages) and the
%                 shared helpers it calls (band_edges, file_tag, subject_ids)
%   'statistics'  "Analysis" and the pipeline's own helpers at the top of
%                 its folder (the list below, not the settings and demo
%                 scripts, nor a study's settings file or helper put there):
%                 the code behind the statistics, for their provenance
%                 (run_statistics; no toolbox part)
%   'clustering'  "Dynamic connectivity/fun/Clustering" (the clustering, the
%                 stability of the number of states and window_matrix, which
%                 scales the windows) and fun/ICA/load_and_concatenate.m, which
%                 reads them (the cached part of the states)
%   (the stage folders found by name, stage_folder: "1- EEG source
%   connectivity", "3- Dynamic connectivity", "4- Analysis")
%   plus the toolboxes they use (S.versions from setup_toolboxes: the
%   content fingerprints of toolbox_check, or the version strings when the
%   check is off): FieldTrip and Brainstorm for stage 1, modkmeans for the
%   clustering. A change of this code or of these toolboxes makes
%   cached outputs stale, so they are recomputed. The settings files,
%   the tests and the documentation are not part of it.
%   [h, code, toolboxes] = code_fingerprint(S, part) also gives the two
%   parts of h: the code's own fingerprint (its files, by name and content)
%   and the toolbox versions, h = hash_text([code toolboxes]); settings_key
%   puts a listed code fingerprint in place of the current one to accept
%   outputs of code that computes the same (equivalent_code.txt).
%   [h, code, toolboxes, h_files] = code_fingerprint(S, part): h_files is h
%   with the toolboxes' fingerprints of their files alone (before 1.5.0:
%   S.versions.files_fingerprints, set by setup_toolboxes when the folders
%   are the validated ones) and toolboxes{2} that part; '' when a toolbox
%   of the part has none (its outputs are then recomputed once).
switch part
    case 'stage1'
        folders = {fullfile(S.root, '1- EEG source connectivity')};
        extra = fullfile(S.root, {'band_edges.m', 'file_tag.m', 'subject_ids.m'});
    case 'clustering'
        dyn = stage_folder(S.root, 'Dynamic connectivity');
        folders = {fullfile(dyn, 'fun', 'Clustering')};
        extra = {fullfile(dyn, 'fun', 'ICA', 'load_and_concatenate.m')};
    case 'statistics'
        folders = {stage_folder(S.root, 'Analysis')};
        top = pipeline_helpers();
        extra = fullfile(S.root, top(isfile(fullfile(S.root, top))));   % those of this pipeline
    otherwise
        error('code_fingerprint:part', 'Unknown part %s', part);
end
files = extra;
for k = 1:numel(folders)
    d = dir(fullfile(folders{k}, '**', '*.m'));
    files = [files, fullfile({d.folder}, {d.name})]; %#ok<AGROW>
end
% relative names, with '/': the same in any folder and on Windows (the
% root without a final separator, whichever separators it is written with)
root = regexprep(strrep(char(S.root), '\', '/'), '/+$', '');
full = strrep(files, '\', '/');
inside = startsWith(full, [root '/'], 'IgnoreCase', ispc);
if ~all(inside)
    error('code_fingerprint:root', '%s is not under S.root (%s)', full{find(~inside, 1)}, S.root);
end
files = sort(cellfun(@(f) f(numel(root) + 2:end), full, 'UniformOutput', false));
missing = files(~cellfun(@isfile, fullfile(S.root, files)));
if ~isempty(missing)                                   % a file not read would count as 'missing' in the key
    error('code_fingerprint:missing', 'Code file not found: %s (S.root = %s)', missing{1}, S.root);
end
code = [file_fingerprint(fullfile(S.root, files)) hash_text(strjoin(files, '|'))];
v = '';
v0 = '';                                             % the same with the fingerprints of the files alone
tb = {'modkmeans'};
if strcmp(part, 'stage1'), tb = {'fieldtrip', 'brainstorm'}; end
if strcmp(part, 'statistics'), tb = {}; end
all0 = ~isempty(tb);                                 % every toolbox of the part has one
if isfield(S, 'versions')
    for f = tb
        if isfield(S.versions, 'fingerprints') && isfield(S.versions.fingerprints, f{1})
            v = [v f{1} '=' S.versions.fingerprints.(f{1}) ';']; %#ok<AGROW>
        elseif isfield(S.versions, f{1})
            v = [v f{1} '=' S.versions.(f{1}) ';']; %#ok<AGROW>
        end
        if isfield(S.versions, 'files_fingerprints') && isfield(S.versions.files_fingerprints, f{1})
            v0 = [v0 f{1} '=' S.versions.files_fingerprints.(f{1}) ';']; %#ok<AGROW>
        else
            all0 = false;
        end
    end
else
    all0 = false;
end
toolboxes = v;
h = hash_text([code v]);
h_files = '';
if all0 && ~strcmp(v0, v)
    h_files = hash_text([code v0]);
else
    v0 = '';
end
if nargout > 3, toolboxes = {v, v0}; end
end

function f = pipeline_helpers()
% the pipeline's own .m files at the top of its folder, but the settings
% and demo scripts (pipeline_settings, run_demo, run_static_demo), in either
% repository: a study's settings file or helper kept in that folder does
% not change the fingerprint (test_output_guards checks that the list holds
% every such file of the pipeline)
f = {'analysis_dir.m', 'available_memory.m', 'band_edges.m', 'bns_run_dir.m', 'cap_channels.m', ...
    'check_settings.m', 'check_subject_table.m', 'code_fingerprint.m', 'default_group_files.m', ...
    'edf_discontinuous.m', 'failure_summary.m', 'file_fingerprint.m', 'file_tag.m', 'get_subject_groups.m', ...
    'group_counts.m', 'gt_window_metrics.m', 'guard_outputs.m', 'hash_text.m', 'parallel_available.m', ...
    'prefix_groups.m', 'psd_dir.m', 'read_subject_table.m', 'run_full_pipeline.m', 'settings_changes.m', ...
    'settings_key.m', 'settings_snapshot.m', 'setup_toolboxes.m', 'stage1_outputs.m', 'stage_folder.m', ...
    'stage_settings.m', 'states_settings.m', 'subject_ids.m', 'subject_table_used.m', 'toolbox_check.m', ...
    'toolbox_manifest.m', 'unused_settings.m'};
end
