function V = settings_snapshot(S)
%SETTINGS_SNAPSHOT The settings that shape the outputs, to compare two runs.
%   V = settings_snapshot(S): S without the fields that change no result
%   (folders, parallel computing, figures, toolbox versions and checks,
%   the names of the output folders, S.replace_outputs, and
%   S.bands_individual unless S.individual_bands), with every file that S
%   names (subject table, network table, language file, caps and atlases
%   given as files) replaced by the fingerprint of its content: a file
%   moved to another folder is the same setting, a file edited is not. A
%   head folder (S.anatomy) by the files that stage 1 reads (surfaces and
%   the caps of S.montages, as get_anatomy), not the leadfields stage 1
%   leaves there. Stored with the outputs of the PSD analysis, the states
%   and the statistics (their provenance files) and compared by
%   settings_changes before outputs are replaced (guard_outputs).
ignore = {'root', 'toolboxes', 'results', 'data', 'parallel', 'max_workers', 'figures', 'figures_within_family', 'toolbox_check', ...
    'toolbox_paths', 'versions', 'stop_on_error', 'save_scouts', 'replace_outputs', 'run_name', ...
    'analysis_name', 'openmeeg_python', 'signal_entropy_dir', 'derived'};
V = rmfield(S, intersect(fieldnames(S), ignore));
if isfield(V, 'bands_individual') && ~(isfield(V, 'individual_bands') && V.individual_bands)
    V = rmfield(V, 'bands_individual');            % not used
end
if isfield(V, 'anatomy') && (ischar(V.anatomy) || isstring(V.anatomy)) && isfolder(char(V.anatomy))
    V.anatomy = head_content(char(V.anatomy), V);
end
for f = {'subs_info', 'network_table', 'language_file', 'anatomy'}
    if isfield(V, f{1}) && (ischar(V.(f{1})) || isstring(V.(f{1}))) && ~isempty(V.(f{1}))
        V.(f{1}) = content(char(V.(f{1})));
    end
end
for f = {'montages', 'atlases'}                    % names, or files given by their path
    if isfield(V, f{1})
        c = cellstr(V.(f{1}));
        for i = 1:numel(c), c{i} = content(c{i}); end
        V.(f{1}) = c;
    end
end
end

function v = head_content(folder, V)
% a head folder (one head, or a folder per subject): the files of each
% head that stage 1 reads (get_anatomy), by content
caps = {};
if isfield(V, 'montages')
    caps = cellfun(@(m) ['channel_' file_tag(m) '.mat'], cellstr(V.montages), 'UniformOutput', false);
end
names = [{'tess_head.mat', 'tess_outerskull.mat', 'tess_innerskull.mat', 'tess_cortex.mat'}, caps(:)'];
d = dir(fullfile(folder, '**', '*.mat'));
d = d(ismember({d.name}, names));
v = ['head:' file_fingerprint(sort(fullfile({d.folder}, {d.name})))];
end

function v = content(p)
% a file named by its path: the fingerprint of its content (a folder: of
% its files); a name that is no file (a shipped cap, an atlas) is kept
v = p;
if isfile(p)
    v = ['file:' file_fingerprint({p})];
elseif isfolder(p)
    d = dir(fullfile(p, '**', '*'));
    d = d(~[d.isdir]);
    v = ['folder:' file_fingerprint(sort(fullfile({d.folder}, {d.name})))];
end
end
