function R = toolbox_check(S)
%TOOLBOX_CHECK Are the toolboxes on the path the versions validated with this pipeline?
%   R = toolbox_check(S) compares, for each toolbox of toolbox_manifest
%   found on the path, the content of its checked files (its files and
%   every .m file of its folders) with the fingerprints of
%   toolbox_reference.json (the versions validated with the pipeline). R:
%   one row per toolbox with its root folder, its fingerprint, the
%   reference, the status, files_fingerprint, that of its files alone (the
%   fingerprint before 1.5.0, for a toolbox with folders; else the
%   fingerprint), and files_accepted: files_fingerprint when the toolbox,
%   folders included, is validated or equivalent and its files are those
%   of the fingerprint listed in toolbox_reference.json under
%   files_before_1_5_0 (outputs keyed with it, before 1.5.0, are then
%   accepted: setup_toolboxes, code_fingerprint), else "". Status:
%   'validated', 'equivalent'
%   (a version listed under "equivalent" in toolbox_reference.json: a
%   published version checked to give the same results as the validated
%   one), 'differs' (another version, or edited files: results
%   may differ), 'not found' (not on the path: not needed by these
%   settings) or 'no reference'.
%   setup_toolboxes calls it and, by S.toolbox_check, warns ('warn', the
%   default), stops ('error') or skips the check ('off'); the fingerprints
%   of FieldTrip and Brainstorm enter the cache keys of stage 1, that of
%   modkmeans the clustering's (code_fingerprint). The files are read once
%   per MATLAB session (file_fingerprint keeps their contents' hashes).
M = toolbox_manifest();
ref = struct();
f = fullfile(S.root, 'toolbox_reference.json');
if isfile(f), ref = jsondecode(fileread(f)); end
n = numel(M);
root = strings(n, 1);  fp = strings(n, 1);  reference = strings(n, 1);  status = strings(n, 1);
fp_files = strings(n, 1);  accepted = strings(n, 1);
for i = 1:n
    w = which(M(i).marker);
    if isempty(w), status(i) = "not found"; continue; end
    d = fileparts(w);
    for k = 1:M(i).up, d = fileparts(d); end
    root(i) = d;
    fp(i) = toolbox_fingerprint(d, M(i).files, M(i).folders);
    fp_files(i) = fp(i);
    if ~isempty(M(i).folders), fp_files(i) = toolbox_fingerprint(d, M(i).files, {}); end
    if isfield(ref, M(i).name)
        reference(i) = ref.(M(i).name);
        eq = strings(0, 1);
        if isfield(ref, 'equivalent') && isfield(ref.equivalent, M(i).name)
            eq = string({ref.equivalent.(M(i).name).fingerprint});
        end
        if fp(i) == reference(i)
            status(i) = "validated";
        elseif ismember(fp(i), eq)
            status(i) = "equivalent";
        else
            status(i) = "differs";
        end
    else
        status(i) = "no reference";
    end
end
for i = find(ismember(status, ["validated", "equivalent"]))'
    if isfield(ref, 'files_before_1_5_0') && isfield(ref.files_before_1_5_0, M(i).name) && ...
            fp_files(i) == string(ref.files_before_1_5_0.(M(i).name))
        accepted(i) = fp_files(i);
    end
end
R = table(string({M.name})', root, fp, reference, status, string({M.version})', fp_files, accepted, ...
    'VariableNames', {'toolbox', 'root', 'fingerprint', 'reference', 'status', 'validated_version', ...
    'files_fingerprint', 'files_accepted'});
end

function h = toolbox_fingerprint(d, patterns, folders)
% fingerprint of the checked files of a toolbox (names relative to its root
% and contents): the files of the patterns and every .m file of the folders
% and their subfolders, each once
files = {};
for p = patterns
    l = dir(fullfile(d, p{1}));
    l = l(~[l.isdir]);
    rel = fileparts(p{1});
    files = [files, fullfile(rel, {l.name})]; %#ok<AGROW>
end
for k = 1:numel(folders)
    l = dir(fullfile(d, folders{k}, '**', '*.m'));
    l = l(~[l.isdir]);
    full = strrep(fullfile({l.folder}, {l.name}), '\', '/');
    base = [regexprep(strrep(d, '\', '/'), '/+$', '') '/'];
    files = [files, cellfun(@(f) f(numel(base) + 1:end), full, 'UniformOutput', false)]; %#ok<AGROW>
end
files = unique(strrep(files, '\', '/'));
if isempty(files), h = "none"; return; end
h = string(hash_text([file_fingerprint(fullfile(d, files)) strjoin(files, '|')]));
end
