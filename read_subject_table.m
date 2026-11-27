function [T, matched] = read_subject_table(S)
%READ_SUBJECT_TABLE The subject table (phenotypes, scores, covariates) as a MATLAB table.
%   T = read_subject_table(S) reads S.subs_info: .csv (any delimiter), .tsv
%   (e.g. BIDS participants.tsv) or .xlsx/.xls. Column names are kept as
%   written ('VariableNamingRule', 'preserve'); 'n/a', 'NA', 'NaN' and
%   empty cells are missing values. The ID column (S.id_column) becomes a
%   string column, without surrounding spaces; IDs must be unique. Text
%   columns holding only numbers - e.g. with decimal commas ("286,5") from
%   Excel with European settings - become numeric. A covariate (of
%   S.covariates, S.correlations, S.covariate_sets; not in
%   S.categorical_covariates) whose values are mostly numbers but not all
%   is an error naming the others ("12 years", "<5"): read as text it would
%   enter as one indicator per value, read as numbers they would be missing
%   values. Numeric columns holding a usual
%   missing-value code (-9999, -999, -99, -9, 99, 999, 9999) far from their
%   other values (more than 10 robust SD from their median) give a warning,
%   once per file and MATLAB session: write them as empty or NA.
%   IDs are matched to the recordings (the subject IDs of the files of
%   S.data, subject_ids) exactly; an ID of the table without an exact match
%   that matches one recording, and only one, ignoring case (sub_001 for
%   SUB_001), or then also ignoring leading zeros of its numbers (sub-1 or
%   1 for sub-01 or 001: Excel drops them), or then also separators at the
%   end (sub-001_ for sub-001), is replaced by the recording's ID, so that
%   every stage finds it. A match that is not one to one (two rows for one
%   recording, two recordings for one row) is not made. Without S.data (not
%   found) IDs are matched exactly only.
%   One row per subject (S.table_id_field, a named token of S.id_fields,
%   e.g. 'subject'): the ID column holds the subjects, and each recording
%   takes the row of the subject its file name gives (matched exactly, then
%   loosely as above); T has one row per recording (ID column: the
%   recording's ID) and the column S.table_id_field (the subject, as in the
%   file names). A subject of the file names matching two rows, two
%   subjects matching one row, or a column of the table named as
%   S.table_id_field stops the run (read_subject_table:two_rows,
%   :subject_rows). Columns per time point (S.wide_by, a named token, e.g.
%   'time'; either kind of table): a column "X T0" (or "X_T0", "X-T0",
%   "X.T0") whose end is a value of the token in the file names (exactly,
%   else ignoring case and leading zeros) gives a column X, each recording's
%   value from the column of its own value; the columns are kept. X already
%   in the table, or one X and value given by two columns, stops the run
%   (read_subject_table:wide_by). What was matched and made is in
%   T.Properties.UserData (subject_rows, wide), which check_subject_table
%   prints; the statistics and the PSD analysis write the table used to
%   their folders (subject_table_used.csv; docs/subject_tables.md: examples).
%   [T, matched] = read_subject_table(S) also returns those replacements
%   (table: table_id, recording_id), which check_subject_table and
%   check_sample_sizes print.
%   Every stage reads the table through this function, and joins it to the
%   EEG features by ID (never by row order). With individual bands
%   (S.individual_bands), the individual alpha frequencies of stage 1
%   (results/Connectivity/iaf.csv) are joined too: columns IAF, IAF_PAF,
%   IAF_CoG, IAF_IRASA, IAF_specparam, ... (usable as covariates); with
%   the spectral profile of the statistics (S.spectral_profile), its measures
%   (results/Connectivity/spectral_profile.csv: alpha_pw_post, exponent_all,
%   ...; spectral_profile_features), once the statistics (or the PSD statistics,
%   for their covariates) has computed them. A covariate of S that needs
%   one of these files while it does not exist yet gives a warning, once
%   per file and MATLAB session (and covariate_matrix an error naming the
%   file if it is used).
%   A joined column never replaces a column of the subject table; the
%   joined columns are listed in T.Properties.UserData.joined (a
%   correlation set's pattern makes them scores only when it names one
%   exactly: set_scales).
%   With the groups taken from the start of the IDs (S.group_column = ''),
%   a column group holds each subject's group (S.groups), for the
%   conditions of S.comparisons and S.correlations.
%   Without a subject table (S.subs_info empty) the table is built from the
%   recordings (those of S.data, or else the stage 1 outputs in
%   S.results): one row per recording ID (S.id_column), a column per named
%   token of S.id_fields read from each recording's file name (e.g.
%   '(?<subject>sub-\d+)_ses-(?<time>T\d)' gives the columns subject and
%   time; tokens that are all numbers become numeric columns), and the
%   group column S.group_column (or group) from the start of the IDs
%   (prefix_groups), unless S.id_fields has a token of that name. With a
%   table, the tokens of S.id_fields are added as columns the table does
%   not have. Comparisons, pairs (S.comparisons .pair_by) and blocks
%   (S.exchangeability_blocks) can then name them.
if isempty(S.subs_info)
    T = recordings_table(S);
    T = add_measures(T, S);
    matched = table(strings(0, 1), strings(0, 1), 'VariableNames', {'table_id', 'recording_id'});
    return
end
if ~isfile(S.subs_info)
    error('read_subject_table:file', 'Subject table not found: %s (S.subs_info)', S.subs_info);
end
[~, ~, ext] = fileparts(S.subs_info);
% the ID column is read as text, so IDs such as 001 keep their zeros
switch lower(ext)
    case {'.xlsx', '.xls'}
        opts = detectImportOptions(S.subs_info, 'VariableNamingRule', 'preserve', 'TextType', 'string');
        if ismember(S.id_column, opts.VariableNames), opts = setvartype(opts, S.id_column, 'string'); end
        T = readtable(S.subs_info, opts);
    otherwise
        if strcmpi(ext, '.tsv')
            delim = {'\t'};
        else
            o = detectImportOptions(S.subs_info, 'FileType', 'text');
            delim = cellstr(o.Delimiter);
        end
        opts = detectImportOptions(S.subs_info, 'FileType', 'text', 'Delimiter', delim, ...
            'DecimalSeparator', decimal_separator(S.subs_info, delim), 'VariableNamingRule', 'preserve', ...
            'TextType', 'string');
        opts = setvaropts(opts, opts.VariableNames, 'TreatAsMissing', {'n/a', 'NA', 'NaN', ''});
        if ismember(S.id_column, opts.VariableNames), opts = setvartype(opts, S.id_column, 'string'); end
        T = readtable(S.subs_info, opts);
end
T = numeric_text_columns(T, S.id_column);
text_covariates(T, S, opts);
lost_numbers(T, S, opts);
missing_codes(T, S);
if ~ismember(S.id_column, T.Properties.VariableNames)
    error('read_subject_table:id', 'Column %s (S.id_column) not in %s; columns: %s%s', S.id_column, ...
        S.subs_info, strjoin(T.Properties.VariableNames, ', '), id_column_hint(T, S));
end
T.(S.id_column) = strtrim(string(T.(S.id_column)));
d = unique(T.(S.id_column)(duplicated_ids(T.(S.id_column))));
if ~isempty(d)
    error('read_subject_table:duplicates', 'Duplicate IDs in %s: %s', S.subs_info, strjoin(d, ', '));
end
if isempty(setting(S, 'table_id_field'))
    [T, matched] = match_recording_ids(T, S);
else
    [T, matched] = subject_rows(T, S);             % one row per subject: a row per recording
end
T = wide_columns(T, S);
T = add_id_fields(T, S, false);
% groups from the start of the IDs (S.group_column = ''): a column group
% holding them, as get_subject_groups assigns them, so that S.comparisons
% and the correlation sets can name the groups ({'group', '==', 'P'})
if isfield(S, 'group_column') && isempty(S.group_column) && isfield(S, 'groups') && ~isempty(S.groups)
    if ismember('group', T.Properties.VariableNames)
        warning('read_subject_table:group', ['S.group_column is empty (groups from the start of the IDs), but %s ' ...
            'has a column group: the comparisons use that column'], S.subs_info);
    else
        g = strings(height(T), 1);  g(:) = missing;
        k = prefix_groups(T.(S.id_column), S.groups);   % the longest group name the ID starts with
        g(k > 0) = string(S.groups(k(k > 0)));
        T.group = g;
    end
end
T = add_measures(T, S);
end

function T = add_measures(T, S)
% individual alpha frequencies of stage 1 (only with bands anchored on
% them: IAF, IAF_PAF, IAF_CoG, ...) and the spectral profile of the
% statistics (alpha_pw_post, exponent_all, ...): joined by ID, so that the statistics can
% test them and use them as covariates
if isfield(S, 'results')
    if isfield(S, 'iaf_used') && S.iaf_used
        T = join_measures(T, S, fullfile(S.results, 'Connectivity', 'iaf.csv'), ...
            {'IAF', 'IAF_PAF', 'IAF_CoG', 'IAF_IRASA', 'IAF_specparam'}, 'stage 1 (run_all)');
    end
    if isfield(S, 'spectral_profile') && S.spectral_profile
        m = {};
        if ~isempty(which('spectral_profile_measures')), m = spectral_profile_measures(); end   % Analysis/fun
        T = join_measures(T, S, fullfile(S.results, 'Connectivity', 'spectral_profile.csv'), m, ...
            'the statistics, or the PSD statistics when a covariate needs it');
    end
end
end

function T = recordings_table(S)
% the table of the recordings when there is no subject table: their IDs,
% the tokens of S.id_fields and the group column from the IDs' start
[stems, ids] = recording_stems(S);
if isempty(ids)
    error('read_subject_table:none', ['No subject table (S.subs_info is empty) and no recordings found to build ' ...
        'one from (S.data with S.file_pattern, or the stage 1 outputs in S.results)']);
end
[ids, first] = unique(ids, 'stable');
T = table(ids, 'VariableNames', {S.id_column});
T.Properties.UserData = struct('stems', {cellstr(stems(first))});
T = add_id_fields(T, S, true);
gcol = 'group';
if isfield(S, 'group_column') && ~isempty(S.group_column), gcol = S.group_column; end
if ~ismember(gcol, T.Properties.VariableNames) && isfield(S, 'groups') && ~isempty(S.groups)
    g = strings(height(T), 1);  g(:) = missing;
    k = prefix_groups(T.(S.id_column), S.groups);  % the longest group name the ID starts with
    g(k > 0) = string(S.groups(k(k > 0)));
    T.(gcol) = g;
end
end

function T = add_id_fields(T, S, built)
% the named tokens of S.id_fields on each recording's file name, as
% columns (joined by ID; a recording whose name does not match: missing,
% with a warning); with a table, only the columns it does not have
if ~isfield(S, 'id_fields') || isempty(S.id_fields), return; end
names = id_field_names(S.id_fields);
if built
    stems = string(T.Properties.UserData.stems(:));  ids = T.(S.id_column);
else
    [stems, ids] = recording_stems(S);
    have = setdiff(intersect(names, T.Properties.VariableNames), cellstr(setting(S, 'table_id_field')));
    if ~isempty(have)
        warning('read_subject_table:id_fields', ['S.id_fields: the subject table already has column(s) %s; ' ...
            'the table''s are used'], strjoin(have, ', '));
    end
    names = setdiff(names, T.Properties.VariableNames, 'stable');
    if isempty(names) || isempty(ids), return; end
end
tok = regexp(cellstr(stems), S.id_fields, 'names', 'once');
bad = cellfun(@isempty, tok);
if any(bad)
    warning('read_subject_table:id_fields_match', ['S.id_fields (%s) does not match %d recording name(s), whose ' ...
        'columns %s are missing: %s'], S.id_fields, nnz(bad), strjoin(names, ', '), strjoin(stems(bad), ', '));
end
[ok, row] = ismember(T.(S.id_column), ids);
for c = names
    v = strings(numel(stems), 1);  v(:) = missing;
    for i = find(~bad(:))'
        v(i) = string(tok{i}.(c{1}));
    end
    col = strings(height(T), 1);  col(:) = missing;
    col(ok) = v(row(ok));
    T.(c{1}) = col;
end
T = numeric_text_columns(T, S.id_column);          % e.g. a session number
end

function names = id_field_names(expr)
% the names of the named tokens (?<name>...) of a regular expression
t = regexp(expr, '\(\?<([A-Za-z]\w*)>', 'tokens');
names = cellfun(@(c) c{1}, t, 'UniformOutput', false);
end

function [stems, ids] = recording_stems(S)
% the recordings' file names without extension and their IDs
% (subject_ids): those of S.data, or else the folders of the stage 1
% outputs (results/Connectivity/cmats/<recording>)
stems = strings(0, 1);
if isfield(S, 'data') && ~isempty(S.data) && isfolder(S.data) && isfield(S, 'file_pattern') && ~isempty(which('get_subs'))
    try
        subs = get_subs(S.data, S.file_pattern);
        [~, st] = cellfun(@fileparts, subs, 'UniformOutput', false);
        stems = unique(string(st(:)), 'stable');
    catch
    end
end
if isempty(stems) && isfield(S, 'results') && isfolder(fullfile(S.results, 'Connectivity', 'cmats'))
    d = dir(fullfile(S.results, 'Connectivity', 'cmats'));
    d = d([d.isdir] & ~startsWith({d.name}, '.'));
    stems = string({d.name}');
end
ids = subject_ids(S, stems);
end

function T = join_measures(T, S, f, measures, maker)
% the columns of a per-recording table of the pipeline (recording, ID,
% measures), joined by ID; missing for an ID it lacks. A missing file that
% covariates of S need: a warning (once per file and session)
persistent warned
if isempty(warned), warned = strings(0); end
if ~isfile(f)
    need = setdiff(intersect(all_covariates(S), measures), T.Properties.VariableNames);
    if ~isempty(need) && ~ismember(string(f), warned)
        warning('read_subject_table:not_joined', ['%s not found (yet): covariate(s) %s, which it holds, are not ' ...
            'in the subject table until %s writes it'], f, strjoin(need, ', '), maker);
        warned(end + 1) = string(f);
    end
    return
end
o = detectImportOptions(f, 'FileType', 'text', 'Delimiter', ',');   % the pipeline writes commas
o = setvartype(o, intersect({'recording', 'ID', 'IAF_source', 'IAF_flag'}, o.VariableNames), 'string');
I = readtable(f, o);
cols = setdiff(I.Properties.VariableNames, [{'recording', 'ID'}, T.Properties.VariableNames], 'stable');
[ok, row] = ismember(T.(S.id_column), I.ID);
for c = cols
    if isnumeric(I.(c{1})), v = nan(height(T), 1); else, v = strings(height(T), 1); end
    v(ok) = I.(c{1})(row(ok));
    T.(c{1}) = v;
end
% the joined columns, named in the table's UserData: a correlation set's
% pattern makes them scores only when it names one exactly (set_scales)
u = T.Properties.UserData;
if ~isstruct(u), u = struct(); end
if ~isfield(u, 'joined'), u.joined = {}; end
u.joined = [u.joined, cols];
T.Properties.UserData = u;
end

function rec = recording_ids(S)
% the subject IDs of the recordings of S.data (subject_ids); none when
% they cannot be listed
rec = strings(0, 1);
if ~isfield(S, 'data') || isempty(S.data) || ~isfolder(S.data) || ~isfield(S, 'file_pattern') || ...
        isempty(which('get_subs'))
    return
end
try
    subs = get_subs(S.data, S.file_pattern);
catch
    return                                          % no recordings there
end
[~, stems] = cellfun(@fileparts, subs, 'UniformOutput', false);
rec = unique(subject_ids(S, stems));
end

function h = id_column_hint(T, S)
% the column of the table holding the most recording IDs, as a suggestion
h = '';
rec = lower(recording_ids(S));
if isempty(rec), return; end
names = T.Properties.VariableNames;
n = zeros(1, numel(names));
for k = 1:numel(names)
    v = T.(names{k});
    if iscellstr(v) || isstring(v) || iscategorical(v) || isnumeric(v)
        n(k) = nnz(ismember(lower(strtrim(string(v))), rec));
    end
end
[m, k] = max(n);
if m > 0
    h = sprintf('. Column %s holds %d of the %d recording IDs (S.id_regexp on the file names): S.id_column = ''%s''?', ...
        names{k}, m, numel(rec), names{k});
end
end

function [T, matched] = match_recording_ids(T, S)
% IDs of the table without an exact recording, matched one to one ignoring
% case (pass 1), then also leading zeros of numbers (pass 2), then also
% separators at the end (pass 3: "X_005_" for X_005), replaced by the
% recording's ID
matched = table(strings(0, 1), strings(0, 1), 'VariableNames', {'table_id', 'recording_id'});
rec = recording_ids(S);
if isempty(rec), return; end
tid = T.(S.id_column);
free_r = rec(~ismember(rec, tid));                 % recordings without an exact row
free_t = find(~ismember(tid, rec) & ~ismissing(tid) & tid ~= "");
keys = loose_keys();
for pass = 1:numel(keys)
    kr = keys{pass}(free_r);  kt = keys{pass}(tid(free_t));
    done_t = false(size(free_t));  done_r = false(size(free_r));
    for i = 1:numel(free_t)
        h = find(kr == kt(i));
        if isscalar(h) && nnz(kt == kr(h)) == 1    % one to one
            matched(end + 1, :) = {tid(free_t(i)), free_r(h)}; %#ok<AGROW>
            tid(free_t(i)) = free_r(h);
            done_t(i) = true;  done_r(h) = true;
        end
    end
    free_t = free_t(~done_t);  free_r = free_r(~done_r);
end
T.(S.id_column) = tid;
end

function keys = loose_keys()
% the keys of the loose ID matching, pass by pass: case ignored; then also
% leading zeros of numbers (Excel drops them); then also separators at the
% end (space, _, -, .)
keys = {@(x) lower(strtrim(x)), @(x) regexprep(lower(strtrim(x)), '(?<![0-9])0+(?=[0-9])', ''), ...
    @(x) regexprep(regexprep(lower(strtrim(x)), '(?<![0-9])0+(?=[0-9])', ''), '[\s_\-.]+$', '')};
end

function [L, matched] = subject_rows(T, S)
% one row per subject (S.table_id_field, a token of S.id_fields): each
% recording takes the row of its subject, matched on the token's value in
% its file name exactly, then loosely (loose_keys) one to one; the long
% table has a row per recording (S.id_column: the recording's ID) and the
% column S.table_id_field (the subject, as in the file names). A
% recording matching two rows, or two subjects of the recordings matching
% one row, stops the run; so do recordings of one ID whose files give
% different subjects. The subjects without a recording and the recordings
% without a row are in L.Properties.UserData.subject_rows (printed by
% check_subject_table)
f = setting(S, 'table_id_field');
if ismember(f, T.Properties.VariableNames)
    error('read_subject_table:subject_rows', ['S.table_id_field = ''%s'': %s has a column %s besides its ID column ' ...
        '%s; with one row per subject the column %s holds the IDs of the rows (rename the table''s)'], f, ...
        S.subs_info, f, S.id_column, f);
end
[stems, ids] = recording_stems(S);
if isempty(ids)
    error('read_subject_table:subject_rows', ['S.table_id_field = ''%s'' (one row per subject) needs the ' ...
        'recordings (S.data with S.file_pattern, or the stage 1 outputs in S.results) to give each its row'], f);
end
[subject, rid] = recording_tokens(S, stems, ids, f);
tid = T.(S.id_column);
vals = unique(subject(~ismissing(subject)), 'stable');
[~, row] = ismember(vals, tid);                    % exact
matched = table(strings(0, 1), strings(0, 1), 'VariableNames', {'table_id', 'recording_id'});
keys = loose_keys();
for pass = 1:numel(keys)
    free_v = find(row == 0);
    free_t = setdiff((1:height(T))', row(row > 0));
    free_t = free_t(~ismissing(tid(free_t)) & tid(free_t) ~= "");
    if isempty(free_v) || isempty(free_t), break; end
    kv = keys{pass}(vals(free_v));  kt = keys{pass}(tid(free_t));
    for i = 1:numel(free_v)
        h = find(kt == kv(i));
        if numel(h) > 1
            error('read_subject_table:two_rows', ['Subject %s (S.table_id_field = ''%s'', in the recordings'' ' ...
                'names) matches %d rows of %s: %s'], vals(free_v(i)), f, numel(h), S.subs_info, strjoin(tid(free_t(h)), ', '));
        end
        if isscalar(h)
            if nnz(kv == kt(h)) > 1
                error('read_subject_table:two_rows', ['Row %s of %s matches subjects %s of the recordings'' names ' ...
                    '(S.table_id_field = ''%s''): name each the same way in the table and the file names'], ...
                    tid(free_t(h)), S.subs_info, strjoin(vals(free_v(kv == kt(h))), ', '), f);
            end
            row(free_v(i)) = free_t(h);
            matched(end + 1, :) = {tid(free_t(h)), vals(free_v(i))}; %#ok<AGROW>
        end
    end
end
[has, k] = ismember(subject, vals);
r = zeros(size(subject));
r(has) = row(k(has));
keep = r > 0;
L = T(r(keep), :);
L.(S.id_column) = rid(keep);
L.(f) = subject(keep);                             % as in the file names (one per row: two stop the run)
L = movevars(L, f, 'After', S.id_column);
u = L.Properties.UserData;
if ~isstruct(u), u = struct(); end
u.subject_rows = struct('field', f, 'n_subjects', numel(unique(r(keep))), ...
    'no_recording', tid(setdiff((1:height(T))', r(keep))), 'no_row', rid(~keep));
L.Properties.UserData = u;
end

function [v, ids] = recording_tokens(S, stems, ids, name)
% the value of the token name of S.id_fields in each recording's file name,
% as written, one per recording ID (missing when the name does not match);
% files of one ID that give different values stop the run
tok = regexp(cellstr(stems), S.id_fields, 'names', 'once');
v = strings(numel(stems), 1);  v(:) = missing;
for i = 1:numel(stems)
    if ~isempty(tok{i}) && ~isempty(tok{i}.(name)), v(i) = strtrim(string(tok{i}.(name))); end
end
[u, ~, j] = unique(ids, 'stable');
w = strings(numel(u), 1);  w(:) = missing;
for k = 1:numel(u)
    x = unique(v(j == k & ~ismissing(v)));
    if numel(x) > 1
        error('read_subject_table:id_fields_values', ['Recording %s: its files give the token %s of S.id_fields ' ...
            'the values %s'], u(k), name, strjoin(x, ', '));
    end
    if isscalar(x), w(k) = x; end
end
v = w;  ids = u;
end

function T = wide_columns(T, S)
% S.wide_by (a token of S.id_fields, e.g. time): a column "X T0", "X_T0",
% "X-T0" or "X.T0" whose suffix is a value of the token in the recordings'
% names (exactly, else ignoring case and leading zeros, one value) gives
% the column X: each recording's value from the column of its own value of
% the token (missing without one). The columns are kept; X already in the
% table, or one X and value given by two columns, stops the run. What was
% taken is in T.Properties.UserData.wide (printed by check_subject_table)
w = setting(S, 'wide_by');
if isempty(w), return; end
[stems, ids] = recording_stems(S);
if isempty(ids)
    error('read_subject_table:wide_by', ['S.wide_by = ''%s'' needs the recordings (S.data with S.file_pattern, ' ...
        'or the stage 1 outputs in S.results) to read each one''s %s'], w, w);
end
[val, rid] = recording_tokens(S, stems, ids, w);
times = unique(val(~ismissing(val)), 'stable');
[ok, k] = ismember(T.(S.id_column), rid);
tv = strings(height(T), 1);  tv(:) = missing;
tv(ok) = val(k(ok));
skip = [{S.id_column, setting(S, 'table_id_field')}, joined_columns(T)];
names = setdiff(T.Properties.VariableNames, skip, 'stable');
keys = loose_keys();
keys = keys(1:2);                                  % a suffix: case and leading zeros
labels = ["exact", "case", "zeros"];
src = strings(0, 1);  base = strings(0, 1);  tval = strings(0, 1);  how = strings(0, 1);
for c = string(names)
    p = regexp(c, '[ _\-.]');                      % the separators of the name
    p = p(p > 1 & p < strlength(c));
    hit = zeros(0, 2);  by = "";
    for pass = 0:numel(keys)
        for q = p
            s = extractAfter(c, q);
            if pass == 0
                t = find(times == s);
            else
                t = find(keys{pass}(times) == keys{pass}(s));
            end
            hit = [hit; repmat(q, numel(t), 1), t(:)]; %#ok<AGROW>
        end
        if ~isempty(hit), by = labels(pass + 1); break; end
    end
    if isempty(hit), continue; end
    if size(hit, 1) > 1
        error('read_subject_table:wide_by', ['Column "%s" of %s: its end fits several values of %s (%s): rename ' ...
            'it'], c, S.subs_info, w, strjoin(times(hit(:, 2)), ', '));
    end
    src(end + 1, 1) = c;  base(end + 1, 1) = extractBefore(c, hit(1));          %#ok<AGROW>
    tval(end + 1, 1) = times(hit(2));  how(end + 1, 1) = by;                      %#ok<AGROW>
end
info = table(src, base, tval, how, 'VariableNames', {'column', 'name', 'value', 'matched'});
missing_any = strings(0, 1);
for b = unique(base, 'stable')'
    m = base == b;
    [~, first] = unique(tval(m), 'stable');
    if nnz(m) ~= numel(first)
        cs = src(m);  tv2 = tval(m);
        d = tv2(setdiff(1:nnz(m), first));
        error('read_subject_table:wide_by', 'Columns %s of %s all give %s at %s %s: keep one', ...
            strjoin('"' + cs(ismember(tv2, d)) + '"', ', '), S.subs_info, b, w, strjoin(unique(d), ', '));
    end
    if ismember(b, T.Properties.VariableNames) || ismember(b, skip)
        error('read_subject_table:wide_by', ['%s has a column "%s" and the per-%s columns %s (S.wide_by): ' ...
            'rename one, so that "%s" is the value of each recording''s own %s'], S.subs_info, b, w, ...
            strjoin('"' + src(m) + '"', ', '), b, w);
    end
    cs = src(m);  ts = tval(m);
    numeric = all(arrayfun(@(x) isnumeric(T.(x)) || islogical(T.(x)), cs));
    if numeric, v = nan(height(T), 1); else, v = strings(height(T), 1); v(:) = missing; end
    for i = 1:numel(cs)
        r = tv == ts(i);
        x = T.(cs(i));
        if numeric, v(r) = double(x(r)); else, v(r) = string(x(r)); end
    end
    T.(b) = v;
    if any(~ismember(tv(ok), ts)), missing_any(end + 1) = b; end %#ok<AGROW>
end
if ~numel(base)
    warning('read_subject_table:wide_by_none', ['S.wide_by = ''%s'': no column of %s ends with a value of %s ' ...
        '(%s) after a space, _, - or .'], w, S.subs_info, w, strjoin(times, ', '));
end
T = numeric_text_columns(T, S.id_column);
u = T.Properties.UserData;
if ~isstruct(u), u = struct(); end
u.wide = info;
u.wide_missing = missing_any;
u.wide_no_value = T.(S.id_column)(ok & ismissing(tv));
T.Properties.UserData = u;
end

function c = joined_columns(T)
c = {};
u = T.Properties.UserData;
if isstruct(u) && isfield(u, 'joined'), c = u.joined; end
end

function v = setting(S, name)
% a setting of S that tables read before check_settings sets its default
v = '';
if isfield(S, name) && ~isempty(S.(name)), v = char(S.(name)); end
end

function c = all_covariates(S)
% the covariates named anywhere in S (comparisons, correlation sets, covariate sets)
c = {};
if isfield(S, 'covariates'), c = cellstr(S.covariates); end
for f = {'correlations', 'covariate_sets'}
    if isfield(S, f{1}) && isstruct(S.(f{1})) && isfield(S.(f{1}), 'covariates')
        for k = 1:numel(S.(f{1})), c = [c, cellstr(S.(f{1})(k).covariates)]; end %#ok<AGROW>
    end
end
c = unique(c);
end

function d = decimal_separator(file, delimiter)
% ',' when the file is not comma-separated and holds numbers with a decimal
% comma (European Excel export): readtable then reads "286,5" correctly;
% with '.', a column holding "400" and "286,5" gets NaN for "286,5", silently
d = '.';
delimiter = strrep(cellstr(delimiter), '\t', char(9));   % '\t' as written for readtable: the tab itself
if any(strcmp(delimiter, ',')), return; end
txt = fileread(file);
sep = regexptranslate('escape', strjoin(delimiter, ''));
if ~isempty(regexp(txt, ['(^|[' sep '])\s*[-+]?\d+,\d+\s*(?=[' sep ']|\r?$)'], 'once', 'lineanchors'))
    d = ',';
end
end

function T = numeric_text_columns(T, id_column)
% Columns read as text whose values are all numbers become numeric. This
% covers decimal commas (tables exported by Excel with Italian or other
% European settings: "286,5"), which readtable leaves as text or, with
% str2double, would read as 2865 (comma taken as a thousands separator).
for v = string(T.Properties.VariableNames)
    if v == id_column || isnumeric(T.(v)) || islogical(T.(v)), continue; end
    x = strtrim(string(T.(v)));
    miss = ismissing(x) | x == "" | ismember(lower(x), ["n/a", "na", "nan"]);
    if all(miss), continue; end
    ok = ~cellfun(@isempty, regexp(cellstr(x(~miss)), '^[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?$', 'once'));
    if all(ok)
        y = nan(size(x));
        y(~miss) = str2double(strrep(x(~miss), ",", "."));
        T.(v) = y;
    end
end
end

function lost_numbers(T, S, opts)
% a numeric column with values that are not empty, not a missing-value code
% and hold digits, but were read as missing ("286,5" in a column of
% numbers with a decimal point, "12 years"): a warning naming them, once
% per file and MATLAB session, since every test then leaves those subjects
% out of that column silently (covariates: text_covariates stops before)
persistent said
if isempty(said), said = {}; end
cols = T.Properties.VariableNames(varfun(@(v) isnumeric(v) && ~islogical(v), T, 'OutputFormat', 'uniform'));
cols = intersect(setdiff(cols, {S.id_column}), opts.VariableNames, 'stable');
if isempty(cols), return; end
o = setvartype(opts, cols, 'string');
o.SelectedVariableNames = cols;
R = readtable(S.subs_info, o);
msg = strings(0, 1);
for i = 1:numel(cols)
    x = strtrim(string(R.(cols{i})));
    v = double(T.(cols{i}));
    lost = isnan(v(:)) & ~ismissing(x(:)) & x(:) ~= "" & ~ismember(lower(x(:)), ["n/a", "na", "nan"]) & ...
        contains(x(:), digitsPattern);
    if any(lost)
        bad = unique(x(lost), 'stable');
        msg(end + 1) = sprintf('%s: %d (%s)', cols{i}, nnz(lost), strjoin('"' + bad(1:min(3, end)) + '"', ', ')); %#ok<AGROW>
    end
end
key = [S.subs_info '|' char(strjoin(msg, ';'))];
if isempty(msg) || ismember(key, said), return; end
said{end + 1} = key;
warning('read_subject_table:lost_values', ['%s: values read as missing in numeric columns (%s): write ' ...
    'them as plain numbers with one decimal mark, or leave them empty'], S.subs_info, strjoin(msg, '; '));
end

function text_covariates(T, S, opts)
% a covariate mostly numeric with values that are not numbers: an error naming them. Read as text
% (readtable's choice when enough values are not numbers), the covariate would enter as one
% indicator per value; read as numbers (its choice otherwise), the others would be missing,
% silently: the file is read again with these columns as text to see them. In a column read as
% numbers, a value without digits ("-", "?") stays a missing value
catg = {};
if isfield(S, 'categorical_covariates'), catg = cellstr(S.categorical_covariates); end
cols = setdiff(intersect(all_covariates(S), intersect(T.Properties.VariableNames, opts.VariableNames)), ...
    [catg, {S.id_column}]);
if isempty(cols), return; end
o = setvartype(opts, cols, 'string');
o.SelectedVariableNames = cols;
R = readtable(S.subs_info, o);
for i = 1:numel(cols)
    c = cols(i);
    v = T.(c{1});
    x = strtrim(string(R.(c{1})));
    use = ~(ismissing(x) | x == "" | ismember(lower(x), ["n/a", "na", "nan"]));
    if isnumeric(v) || islogical(v)
        num = ~isnan(double(v(:))) | ~contains(x, digitsPattern);
    else
        num = ~isnan(str2double(strrep(x, ",", ".")));
    end
    num = num(use);  x = x(use);
    if ~isempty(x) && mean(num) >= 0.5 && ~all(num)
        bad = unique(x(~num), 'stable');
        error('read_subject_table:text_covariate', ['Covariate %s in %s: %d of %d values are numbers, the others ' ...
            'are not (%s). Read as text, it would enter as one indicator per value: correct them (or leave them ' ...
            'empty), or name it in S.categorical_covariates if it codes categories'], c{1}, S.subs_info, ...
            nnz(num), numel(num), strjoin('"' + bad(1:min(5, end)) + '"', ', '));
    end
end
end

function missing_codes(T, S)
% numeric columns with a usual missing-value code far from their other values: a warning, once per file and session
persistent warned
if isempty(warned), warned = strings(0, 1); end
if ismember(string(S.subs_info), warned), return; end
codes = [-9999, -999, -99, -9, 99, 999, 9999];
found = strings(0, 1);
for v = string(T.Properties.VariableNames)
    if v == string(S.id_column) || ~isnumeric(T.(v)), continue; end
    x = double(T.(v)(:));
    x = x(~isnan(x));
    hit = ismember(x, codes);
    if ~any(hit) || nnz(~hit) < 3, continue; end
    o = x(~hit);
    s = 1.4826 * median(abs(o - median(o)));
    if s == 0, s = std(o); end
    if s == 0, continue; end
    far = hit & abs(x - median(o)) > 10 * s;
    for k = unique(x(far))'
        found(end + 1) = sprintf('%s: %g (%d times)', v, k, nnz(x == k)); %#ok<AGROW>
    end
end
if ~isempty(found)
    warned(end + 1) = string(S.subs_info);
    warning('read_subject_table:missing_codes', ['%s: values that look like missing-value codes, far from the ' ...
        'other values of their column: %s. They are used as numbers; write missing values as empty or NA'], ...
        S.subs_info, strjoin(found, ', '));
end
end

function tf = duplicated_ids(ids)
[~, first] = unique(ids, 'stable');
tf = true(size(ids));
tf(first) = false;
end
