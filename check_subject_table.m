function report = check_subject_table(S, sizes)
%CHECK_SUBJECT_TABLE The subject table against the recordings, before anything is computed.
%   report = check_subject_table(S), with S checked (setup_toolboxes), is
%   called by run_full_pipeline before stage 1 when a stage that uses the
%   table will run (any after stage 1), so that a table that does not fit the
%   recordings stops the run at once instead of after hours of stage 1. It
%   reads the table (read_subject_table: IDs matched to the recordings
%   exactly, or one to one ignoring case, leading zeros and separators at
%   the end, printed; one row per subject or columns per time point when
%   S.table_id_field or S.wide_by are set) and the
%   recordings of S.data (get_subs, subject_ids), and
%   - lists the recordings without a row and the rows without a recording;
%   - checks that S.group_column is a column, and counts the recordings of
%     each group of S.groups and those in none (left out of the group analyses);
%   - checks that no recording is in both groups of a comparison;
%   - checks that every column named by S.comparisons and by the
%     covariates of S.covariates, S.correlations and S.covariate_sets is
%     in the table (a covariate the pipeline makes with these settings
%     excepted: a measure of the spectral profile with S.spectral_profile,
%     the IAF with bands anchored on it), and that every correlation set
%     matches a numeric column;
%   - prints the sample size of every comparison and correlation set, with
%     the covariates each can use (check_sample_sizes).
%   Errors (check_subject_table:*): the table not found; no recording with a
%   row (with examples of both kinds of ID, to fix S.id_regexp or
%   S.id_column); S.group_column not a column; no recording in S.groups;
%   a recording in both groups of a comparison;
%   a column of a comparison condition or of a covariate (S.covariates,
%   S.correlations, S.covariate_sets) not in the table; a correlation set
%   whose regular expression matches no numeric column. Otherwise a short summary, with
%   the columns of every correlation set.
%   - checks the column of S.exchangeability_blocks and that every
%     recording of a comparison has a block;
%   - for a paired or group x change comparison (pair_by): its pair_by,
%     change and covariate columns, and its pairs (comparison_units: a
%     subject with two recordings on one side, or in both groups of a
%     change comparison, stops the run; subjects on one side only are
%     named); a warning (check_subject_table:same_subject) when a group
%     comparison has recordings of the same subject (by a pair_by column of
%     another comparison) in both groups, or two or more in one group.
%   Without a subject table (S.subs_info empty) the same checks on the
%   table built from the recordings (read_subject_table: their IDs, the
%   columns of S.id_fields, the groups from the start of the IDs unless
%   S.id_fields names S.group_column). Without recordings
%   in S.data, the recordings of stage1_summary.csv are checked; without
%   either, nothing (stage 1 reports the missing recordings).
%   With one row per subject (S.table_id_field) or columns per time point
%   (S.wide_by), it prints the subjects and the recordings that have a row,
%   the loose matches and the columns made per time point, and writes the
%   table actually used, one row per recording, to
%   <S.results>/subject_table_used.csv (report.table_used).
%   report: struct with the recordings (ids), those without a row
%   (no_row), the rows without a recording (no_recording: the subjects
%   without one, with one row per subject), the IDs matched loosely
%   (matched), the recordings per group (n_group) and the sample sizes
%   (sizes, check_sample_sizes).
%   report = check_subject_table(S, false): without the sample sizes (the
%   statistics and the PSD statistics, which check the table this way
%   when they start, also when run alone, and print the sample sizes
%   themselves).
if nargin < 2, sizes = true; end
report = struct('ids', strings(0, 1), 'no_row', strings(0, 1), 'no_recording', strings(0, 1), ...
    'matched', table(), 'n_group', [], 'sizes', table(), 'table_used', '');
fprintf('Subject table: ');
built = isempty(S.subs_info);
if built
    fields = '';
    if isfield(S, 'id_fields') && ~isempty(S.id_fields)
        fields = sprintf(' and the columns of S.id_fields (%s)', S.id_fields);
    end
    fprintf('none (S.subs_info is empty): built from the recordings'' IDs%s\n', fields);
elseif ~isfile(S.subs_info)
    error('check_subject_table:file', 'Subject table not found: %s (S.subs_info)', S.subs_info);
else
    fprintf('%s\n', S.subs_info);
end
try
    subs = get_subs(S.data, S.file_pattern);
catch err                                         % no recordings there: those of stage 1, if any
    f = fullfile(S.results, 'Connectivity', 'stage1_summary.csv');
    if ~isfile(f)                                 % stage 1 will say so
        fprintf('  not checked: %s\n', err.message);
        return
    end
    Q = readtable(f, 'Delimiter', ',', 'TextType', 'string');
    subs = cellstr(Q.file);
    fprintf('  (%s: the recordings of stage1_summary.csv)\n', err.message);
end
[~, stems] = cellfun(@fileparts, subs, 'UniformOutput', false);
ids = subject_ids(S, stems);
[T, matched] = read_subject_table(S);
tid = T.(S.id_column);
has = ismember(ids, tid);
report.ids = ids;  report.matched = matched;
report.no_row = ids(~has);
report.no_recording = tid(~ismember(tid, ids));
u = T.Properties.UserData;
rows = isstruct(u) && isfield(u, 'subject_rows');
if rows                                            % one row per subject (S.table_id_field)
    r = u.subject_rows;
    report.no_recording = r.no_recording;
    fprintf('  one row per subject (S.table_id_field = ''%s''): %d subjects with recordings, %d recordings\n', ...
        r.field, r.n_subjects, height(T));
end
if height(matched)
    what = 'IDs';
    if rows, what = sprintf('subjects (table -> %s of the file names)', u.subject_rows.field); end
    fprintf('  %s matched ignoring case, leading zeros or separators at the end: %s\n', what, ...
        strjoin(matched.table_id + " -> " + matched.recording_id, ', '));
end
if isstruct(u) && isfield(u, 'wide')               % columns per time point (S.wide_by)
    report_wide(u, S);
end
if rows || (isfield(S, 'wide_by') && ~isempty(S.wide_by))
    report.table_used = write_table_used(T, S);
    fprintf('  table used (one row per recording): %s\n', report.table_used);
end
if ~any(has)
    error('check_subject_table:none', ['No recording has a row in the subject table: recording IDs (S.id_regexp ' ...
        'on the file names) such as %s, table IDs (column %s) such as %s. Fix S.id_regexp or S.id_column'], ...
        strjoin(ids(1:min(3, end)), ', '), S.id_column, strjoin(tid(1:min(3, end)), ', '));
end
fprintf('  %d recordings, %d with a row', numel(ids), nnz(has));
if any(~has), fprintf('; without a row (left out of the group analyses): %s', some(ids(~has))); end
fprintf('\n');
if ~isempty(report.no_recording)
    fprintf('  %d row(s) without a recording (not used): %s\n', numel(report.no_recording), some(report.no_recording));
end
% groups
Tr = T(ismember(tid, ids), :);
if ~isempty(S.group_column)
    if ~ismember(S.group_column, T.Properties.VariableNames)
        error('check_subject_table:group_column', 'S.group_column: %s is not a column of %s; columns: %s', ...
            S.group_column, table_name(S), strjoin(T.Properties.VariableNames, ', '));
    end
    g = lower(strtrim(string(Tr.(S.group_column))));
    [~, gi] = ismember(g, lower(strtrim(string(S.groups))));
else
    gi = prefix_groups(Tr.(S.id_column), S.groups);   % the longest group name the ID starts with
end
report.n_group = accumarray(gi(gi > 0), 1, [numel(S.groups), 1])';
if ~any(gi)
    src = 'the start of the IDs';
    if ~isempty(S.group_column), src = ['column ' S.group_column]; end
    error('check_subject_table:groups', 'No recording is in a group of S.groups (%s) by %s', ...
        strjoin(S.groups, ', '), src);
end
fprintf('  groups: %s', strjoin(compose('%s %d', string(S.groups(:)), report.n_group(:)), ', '));
if any(gi == 0), fprintf('; in none (left out): %s', some(Tr.(S.id_column)(gi == 0))); end
fprintf('\n');
% columns named by the comparisons and the covariates
made = {};                                      % the covariates these settings make later
if S.spectral_profile, made = spectral_profile_measures(); end
if isfield(S, 'iaf_used') && S.iaf_used, made = [made, {'IAF', 'IAF_PAF', 'IAF_CoG', 'IAF_IRASA', 'IAF_specparam'}]; end
cols = T.Properties.VariableNames;
blocks = '';
if isfield(S, 'exchangeability_blocks'), blocks = S.exchangeability_blocks; end
if ~isempty(blocks) && ~ismember(blocks, cols)
    error('check_subject_table:column', 'S.exchangeability_blocks: column %s not in the subject table (columns: %s)', ...
        blocks, strjoin(cols, ', '));
end
pair_cols = {};                                 % the columns naming each recording's subject
for k = 1:numel(S.comparisons)
    if isfield(S.comparisons(k), 'pair_by') && ~isempty(S.comparisons(k).pair_by)
        pair_cols{end + 1} = S.comparisons(k).pair_by; %#ok<AGROW>
    end
end
pair_cols = intersect(unique(pair_cols), cols);
for k = 1:numel(S.comparisons)
    c = S.comparisons(k);
    spec = [c.A; c.B];
    paired = isfield(c, 'pair_by') && ~isempty(c.pair_by);
    if paired && isfield(c, 'change') && ~isempty(c.change), spec = [spec; c.change{1}; c.change{2}]; end %#ok<AGROW>
    if isempty(spec) && ~paired, continue; end
    bad = setdiff(spec(:, 1), cols);  bad = bad(:);
    if paired && ~ismember(c.pair_by, cols), bad = [bad; {c.pair_by}]; end %#ok<AGROW>
    if paired && isfield(c, 'covariates'), bad = [bad; reshape(setdiff(setdiff(cellstr(c.covariates), cols), made), [], 1)]; end %#ok<AGROW>
    if ~isempty(bad)
        error('check_subject_table:column', 'Comparison %s: column(s) %s not in the subject table', ...
            c.name, strjoin(bad, ', '));
    end
    if paired                                    % pairs of recordings of the same subject
        U = comparison_units(Tr, c, blocks, S.id_column);   % its errors stop the run here (a subject twice on one side, ...)
        if strcmp(U.kind, 'paired')
            fprintf('  comparison %s: %d pairs (paired by %s)\n', c.name, U.n_units, c.pair_by);
        else
            fprintf('  comparison %s: %d and %d subjects with both recordings (change, paired by %s)\n', c.name, ...
                nnz(U.isA), nnz(~U.isA), c.pair_by);
        end
        continue
    end
    % a recording in both groups of a comparison: every analysis of it
    % stops (the feature families refuse it; the NBS, the network
    % enrichment, the edge tables and the group matrices too), so before
    % anything is computed
    inA = select_subjects(Tr, c.A);  inB = select_subjects(Tr, c.B);
    both = inA & inB;
    if any(both)
        error('check_subject_table:comparison', 'Comparison %s: %d recording(s) in both of its groups (A and B): %s', ...
            c.name, nnz(both), some(Tr.(S.id_column)(both)));
    end
    comparison_units(Tr, c, blocks, S.id_column);   % blocks: every recording of the comparison has one
    % the same subject in both groups, or twice in one (by a column that
    % pairs the recordings elsewhere): a group comparison treats its
    % recordings as independent
    for pc = pair_cols(:)'
        v = strtrim(string(Tr.(pc{1})));
        known = ~ismissing(v) & v ~= "";
        same = intersect(v(inA & known), v(inB & known));
        [u, ~, j] = unique(v((inA | inB) & known));
        twice = setdiff(u(accumarray(j, 1) > 1), same);
        if ~isempty(same) || ~isempty(twice)
            warning('check_subject_table:same_subject', ['Comparison %s: subjects (column %s) with recordings in ' ...
                'both groups: %s; with two or more recordings in one group: %s. A group comparison treats every ' ...
                'recording as independent: to compare the recordings of each subject, set its pair_by; to compare ' ...
                'groups, select one recording per subject (or their change: pair_by and change)'], c.name, pc{1}, ...
                some_or_none(same), some_or_none(twice));
        end
    end
end
need = S.covariates;
for k = 1:numel(S.correlations), need = [need, S.correlations(k).covariates]; end %#ok<AGROW>
for k = 1:numel(S.covariate_sets), need = [need, S.covariate_sets(k).covariates]; end %#ok<AGROW>
bad = setdiff(setdiff(need, cols), made);       % a covariate set too: skipping it would leave its tests
if ~isempty(bad)                                % undone for a typo, as a correlation set matching nothing
    off = intersect(bad, spectral_profile_measures());
    hint = '';
    if ~isempty(off), hint = sprintf('; %s: measures of the spectral profile, made only with S.spectral_profile = true', strjoin(off, ', ')); end
    error('check_subject_table:column', ['Covariate(s) %s not in the subject table (S.covariates, ' ...
        'S.correlations, S.covariate_sets)%s'], strjoin(bad, ', '), hint);
end
% every correlation set (and covariate set with its own columns) matches
% at least one numeric column of the table: a set that matches none would
% not be tested at all (a typo in its regular expression)
sets = struct('name', {}, 'columns', {}, 'covariates', {});
for k = 1:numel(S.correlations)
    sets(end + 1) = struct('name', S.correlations(k).name, 'columns', S.correlations(k).columns, ...
        'covariates', {S.correlations(k).covariates}); %#ok<AGROW>
end
for k = 1:numel(S.covariate_sets)
    if isfield(S.covariate_sets(k), 'columns') && ~isempty(S.covariate_sets(k).columns)
        sets(end + 1) = struct('name', S.covariate_sets(k).name, 'columns', S.covariate_sets(k).columns, ...
            'covariates', {S.covariate_sets(k).covariates}); %#ok<AGROW>
    end
end
for k = 1:numel(sets)
    sc = set_scales(T, sets(k).columns, sets(k).covariates, S);   % joined measures: only when named exactly
    sc = sc(arrayfun(@(v) isnumeric(T.(v)) || islogical(T.(v)), sc));
    p = char(sets(k).columns);
    if isempty(sc) && any(cellfun(@(m) strcmp(p, m) || strcmp(p, ['^' m '$']), made))
        fprintf('  correlation set %s: %s, made later by these settings\n', sets(k).name, p);
        continue
    end
    if isempty(sc)
        error('check_subject_table:correlations', ['Correlation set %s: no numeric column of the subject table ' ...
            'matches ''%s'' (a typo would leave the set untested). Numeric columns: %s'], sets(k).name, ...
            sets(k).columns, some(string(cols(cellfun(@(v) isnumeric(T.(v)), cols)))));
    end
    fprintf('  correlation set %s: %d column(s): %s\n', sets(k).name, numel(sc), some(sc));
end
if sizes, report.sizes = check_sample_sizes(S, ids(has)); end
end

function report_wide(u, S)
% the columns made per time point (S.wide_by), and the recordings left without a value
W = u.wide;
if ~height(W), return; end
for b = unique(W.name, 'stable')'
    m = W.name == b;
    loose = W.matched(m) ~= "exact";
    note = '';
    if any(loose), note = sprintf(' (%s matched ignoring case or leading zeros)', strjoin(W.column(m & W.matched ~= "exact"), ', ')); end
    fprintf('  column %s from %s (S.wide_by = ''%s'')%s\n', b, strjoin('"' + W.column(m) + '"', ', '), S.wide_by, note);
end
if ~isempty(u.wide_no_value)
    fprintf('  recordings without a value of %s in their file name (per-%s columns missing): %s\n', S.wide_by, ...
        S.wide_by, some(u.wide_no_value));
end
if ~isempty(u.wide_missing)
    fprintf('  columns missing for recordings whose %s has no column of its own: %s\n', S.wide_by, ...
        strjoin(u.wide_missing, ', '));
end
end

function f = write_table_used(T, S)
% the table actually used, one row per recording (without the measures the
% pipeline joins from its own outputs), next to the results
u = T.Properties.UserData;
if isstruct(u) && isfield(u, 'joined'), T = removevars(T, intersect(u.joined, T.Properties.VariableNames)); end
T.Properties.UserData = [];
if ~isfolder(S.results), mkdir(S.results); end
f = fullfile(S.results, 'subject_table_used.csv');
writetable(T, f);
end

function s = table_name(S)
s = S.subs_info;
if isempty(s), s = 'the table built from the recordings'; end
end

function s = some_or_none(x)
s = 'none';
if ~isempty(x), s = some(x); end
end

function s = some(x)
% up to 10 of x, and how many more
x = string(x(:));
s = strjoin(x(1:min(10, end)), ', ');
if numel(x) > 10, s = sprintf('%s and %d more', s, numel(x) - 10); end
end
