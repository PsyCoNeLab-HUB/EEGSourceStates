function check_state_outputs(S, tag)
%CHECK_STATE_OUTPUTS The states of one band and inverse are those the current settings and stage 1 outputs give, or stop.
%   check_state_outputs(S, tag), tag '<inv>_<band>_<conn>': the states of
%   stage 3 in Results/CAT_IC_dyn_<tag>.mat of bns_run_dir(S) (none: nothing
%   to check, their families say so). Stops when
%   - they were made with other settings of the states (states_settings,
%     stored with them by stage 3; states of an earlier version: the
%     settings of provenance_stage3.mat): run_statistics:states. This stop
%     cannot be overridden: such states are not those the settings describe;
%   - the current subject table and ID settings give their recordings
%     other IDs or groups than stage 3 gave them (provenance_stage3.mat,
%     tags): run_statistics:states_recordings;
%   - they were made from other stage 1 outputs than those there now: a
%     recording computed again (its file or the stage 1 settings changed),
%     or recordings added or left out since: run_statistics:states_stage1.
%     Stage 3 stores the key of every output it clustered (stage1 in
%     CAT_IC_dyn_<tag>.mat, since 1.4.0; states made earlier are not
%     checked for this). The info of every stage 1 output is read once per
%     MATLAB session while the files stay the same (cached by their
%     names, sizes and dates).
%   Called by run_statistics for every band and inverse before any test,
%   and by the scripts that read the states (load_bns_features, used by
%   the family scripts; window_measures, state_network_contrast,
%   compute_language_network_strength), so that one called on its own
%   checks the states it reads too.
run = bns_run_dir(S);
f = fullfile(run, 'Results', ['CAT_IC_dyn_' tag '.mat']);
if ~isfile(f), return; end
vars = who('-file', f);
pf = fullfile(run, 'provenance_stage3.mat');
prov = [];
if isfile(pf), prov = getfield(load(pf, 'provenance'), 'provenance'); end
if ismember('states', vars)
    old = getfield(load(f, 'states'), 'states');
elseif ~isempty(prov)
    old = states_settings(prov.settings);
else
    return                                           % nothing to compare with
end
d = settings_changes(old, states_settings(S));
if ~isempty(d)
    error('run_statistics:states', ['The states of %s in %s were made with other settings of the ' ...
        'states (%s): run the states again with these settings (run_full_pipeline(S, ''from'', 3)), ' ...
        'or give S.run_name of the run that has them'], tag, run, strjoin(d, ', '));
end
% the recordings of the states, with the subject IDs and groups stage 3
% gave them (provenance_stage3.mat, tags): the same under the current
% subject table and ID settings (S.subs_info, S.id_column, S.id_regexp,
% S.group_column), else the states would be tested with other subjects'
% covariates or groups
if ~isempty(prov) && isfield(prov, 'tags') && ~isempty(prov.tags)
    r = prov.tags(strcmp({prov.tags.tag}, tag));
    if ~isempty(r), same_recordings(S, r(end), tag, run); end
end
if ismember('stage1', vars)
    same_stage1(S, tag, f, getfield(load(f, 'stage1'), 'stage1'), run);
end
end

function same_recordings(S, r, tag, run)
% the IDs and groups that the current settings give the recordings r.subjects
% against those the states stored (r.ids, r.groups)
ws = warning('off', 'all');                          % (recordings in no group: said elsewhere)
c = onCleanup(@() warning(ws));
[ids, g] = get_subject_groups(S, r.subjects);
clear c
g_now = strings(numel(g), 1);
g_now(g > 0) = string(S.groups(g(g > 0)));
was = lower(strtrim(string(r.groups(:))));
bad = find(string(ids(:)) ~= string(r.ids(:)) | lower(strtrim(g_now)) ~= was, 1);
if isempty(bad), return; end
error('run_statistics:states_recordings', ['The states of %s in %s were made with other subject IDs or groups ' ...
    'than the current subject table and ID settings give (S.subs_info, S.id_column, S.id_regexp, ' ...
    'S.group_column): %s was %s in %s, now %s in %s. Run the states again (run_full_pipeline(S, ''from'', 3)), ' ...
    'or use the table and settings they were made with'], tag, run, string(r.subjects{bad}), string(r.ids(bad)), ...
    string(r.groups(bad)), ids(bad), group_or_none(g_now(bad)));
end

function t = group_or_none(g)
t = g;
if ismissing(g) || g == "", t = "no group"; end
end

function same_stage1(S, tag, f, st, run)
% the recordings and stage 1 keys the states were made from (st.subjects,
% st.keys) against the stage 1 outputs the states would be made from now
% (stage1_outputs)
persistent checked
if isempty(checked), checked = containers.Map(); end
inv = S.inv(cellfun(@(v) startsWith(tag, [v '_']), S.inv));
conn = ['_' S.conn{S.co}];
if isempty(inv) || ~endsWith(tag, conn), return; end   % not a tag of these settings: run_statistics says so
inv = inv{1};
band = tag(numel(inv) + 2:end - numel(conn));
% cheap fingerprint of what the check reads: the states' file, the
% recordings of S.data and their stage 1 outputs of this band, the subject
% table and the settings that select the recordings
names = get_subs(S.data, S.file_pattern);
[~, stems] = cellfun(@fileparts, names, 'UniformOutput', false);
stems = unique(stems);
tag_ma = [file_tag(S.montages{1}) '_' file_tag(S.atlases{1})];
files = [{f}, fullfile(S.results, 'Connectivity', 'cmats', stems(:)', sprintf('cmats_%s_%s_%s.mat', inv, tag_ma, band))];
if ischar(S.subs_info) || isstring(S.subs_info), files{end + 1} = char(S.subs_info); end
stamp = strings(1, numel(files));
for i = 1:numel(files)
    d = dir(files{i});
    if isempty(d), stamp(i) = files{i} + ":missing"; else, stamp(i) = sprintf('%s:%d:%.10f', files{i}, d(1).bytes, d(1).datenum); end
end
sel = struct('groups', {S.groups}, 'group_column', S.group_column, 'id_column', S.id_column, ...
    'id_regexp', S.id_regexp, 'NCs', S.NCs, 'co', S.co, 'state_conn', S.state_conn);
% and the stage 1 key of these settings (without a recording: settings,
% code, toolboxes), so that a stage 1 setting changed in the same MATLAB
% session, without stage 1 run again, is checked again
key = hash_text([char(strjoin(stamp, '|')) jsonencode(sel) jsonencode(st) settings_key(S, '', inv, band)]);
if isKey(checked, key), return; end
ws = warning('off', 'all');                          % (stage1_outputs' warnings: said when the states were made)
c = onCleanup(@() warning(ws));
[subs, ~, ~, ~, keys] = stage1_outputs(S, inv, band);
clear c
subs = string(subs(:));  keys = string(keys(:));
was = string(st.subjects(:));  was_keys = string(st.keys(:));
added = setdiff(subs, was);  gone = setdiff(was, subs);
if ~isempty(added) || ~isempty(gone)
    what = strings(0, 1);
    if ~isempty(added), what(end + 1) = sprintf('added since: %s', strjoin(added, ', ')); end
    if ~isempty(gone), what(end + 1) = sprintf('no longer there: %s', strjoin(gone, ', ')); end
    error('run_statistics:states_stage1', ['The states of %s in %s were made from other recordings than ' ...
        'stage 1 has now (%s): run the states again (run_full_pipeline(S, ''from'', 3)), so that every ' ...
        'family tests the same recordings'], tag, run, strjoin(what, '; '));
end
[~, ia, ib] = intersect(subs, was, 'stable');
bad = find(keys(ia) ~= was_keys(ib), 1);
if ~isempty(bad)
    error('run_statistics:states_stage1', ['The states of %s in %s were made from other stage 1 outputs ' ...
        'of %s than those there now (computed again since: its recording or the stage 1 settings changed): ' ...
        'run the states again (run_full_pipeline(S, ''from'', 3))'], tag, run, subs(ia(bad)));
end
checked(key) = true;
end
