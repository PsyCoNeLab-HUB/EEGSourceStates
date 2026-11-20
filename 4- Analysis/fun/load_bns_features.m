function F = load_bns_features(S, file, var, labelset, tag, params, rename)
%LOAD_BNS_FEATURES Stage 3 features of every group as one long table.
%   F = load_bns_features(S, file, var, labelset, tag, params, rename)
%   file      file stem of stage 3 ('microfeatures', 'GT_metrics', 'language_GT_metrics')
%   var       variable stem ('microfeatures', 'GT', 'language_GT')
%   labelset  'raw' (Results) or 'smoothed' (Results - smoothing)
%   tag       '<inv>_<band>_<conn>', e.g. 'eloreta_beta1_wpli'
%   params    fields to load ({} = every per-subject numeric field)
%   rename    n x 2 cell {field, output name} (e.g. MeanGFP -> MeanGCP)
%   F: id, feature, state, value. Subjects are named by the ID lists saved
%   with the features (stage 3), so they are joined to the subject table by
%   ID and never by row order. Every file must carry the run
%   fingerprint of CAT_IC_dyn_<tag>.mat (stage 3), so no file of another run
%   is mixed in, and the states must be those of the current settings and
%   stage 1 outputs (check_state_outputs, as run_statistics checks them:
%   also when a family script is called on its own). Matrices per subject (transition
%   matrices) give one feature per cell, named <field>_<from>to<to>.
if nargin < 7, rename = cell(0, 2); end
switch labelset
    case 'raw',      folder = fullfile(bns_run_dir(S), 'Results');           prefix = '';
    case 'smoothed', folder = fullfile(bns_run_dir(S), 'Results - smoothing'); prefix = 'poulsen_temporal_smoothed_';
    otherwise, error('load_bns_features:labelset', 'labelset is raw or smoothed');
end
check_state_outputs(S, tag);
run_id = current_run(S, tag);
rows = {};
for g = 1:numel(S.group_files)
    f = fullfile(folder, sprintf('%s_%s_%s.mat', file, S.group_files{g}, tag));
    if ~isfile(f), continue; end
    D = load(f);
    R = D.([prefix var '_' S.group_files{g}]);
    if ~isfield(R, 'run_id') || ~strcmp(R.run_id, run_id)
        error('load_bns_features:stale', ['%s does not come from the stage 3 run of CAT_IC_dyn_%s.mat ' ...
            '(an earlier or interrupted run): run stage 3 again'], f, tag);
    end
    ids = string(R.ids);
    keep = params;
    if isempty(keep)                                  % every per-subject numeric field
        names = fieldnames(R);
        keep = names(cellfun(@(n) iscell(R.(n)) && numel(R.(n)) == numel(ids) && ~isempty(R.(n)) && ...
            isnumeric(R.(n){1}), names) & ~ismember(names, {'MSClass', 'GFP', 'DurationDist', 'GFPDist'}));
    end
    for k = 1:numel(keep)
        name = keep{k};
        out = name;
        r = strcmp(rename(:, 1), name);
        if any(r), out = rename{r, 2}; end
        for s = 1:numel(ids)
            v = double(R.(name){s});
            if ~isvector(v) && ~isscalar(v)                 % K x K matrix: one feature per cell
                [i, j] = find(true(size(v)));
                for c = 1:numel(i)
                    if i(c) == j(c), continue; end          % no self-transition between segments
                    rows{end + 1} = {ids(s), sprintf('%s_%dto%d', out, i(c), j(c)), 0, v(c)}; %#ok<AGROW>
                end
                continue
            end
            v = v(:);
            st = (1:numel(v))';
            if numel(v) == 1, st = 0; end
            for c = 1:numel(v)
                rows{end + 1} = {ids(s), out, st(c), v(c)}; %#ok<AGROW>
            end
        end
    end
end
if isempty(rows)
    error('load_bns_features:none', 'No %s files of %s in %s', file, tag, folder);
end
rows = vertcat(rows{:});
F = table(string(rows(:, 1)), string(rows(:, 2)), cell2mat(rows(:, 3)), cell2mat(rows(:, 4)), ...
    'VariableNames', {'id', 'feature', 'state', 'value'});
end

function run_id = current_run(S, tag)
% run fingerprint of the current stage 3 results of TAG
f = fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']);
w = whos('-file', f);
if ~ismember('run_id', {w.name})
    error('load_bns_features:stale', '%s was made by an older version of stage 3: run stage 3 again', f);
end
R = load(f, 'run_id');
run_id = R.run_id;
end
