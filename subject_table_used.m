function [fp, T] = subject_table_used(S, folder)
%SUBJECT_TABLE_USED The subject table a run used, one row per recording, and its fingerprint.
%   [fp, T] = subject_table_used(S): with one row per subject
%   (S.table_id_field) or columns per time point (S.wide_by), T is the table
%   that read_subject_table gives, one row per recording (the recording's ID
%   in S.id_column, the subject's row, the columns made per time point),
%   without the measures the pipeline joins from its own outputs; fp is its
%   fingerprint: a hash of its text (as written below) and of
%   S.table_id_field and S.wide_by. With both options off (their default
%   ''), fp = '' and T is empty: the table is the file S.subs_info itself.
%   [fp, T] = subject_table_used(S, folder) also writes T to
%   <folder>/subject_table_used.csv and prints where, with the fingerprint.
%   Called by the statistics (run_statistics: <analysis folder>/Statistical
%   analysis/) and the PSD analysis (run_psd_analysis: results/PSD/<run>/),
%   which store fp in their provenance (subject_table_used); nothing is
%   written with the options off.
fp = '';
T = table();
on = @(f) isfield(S, f) && ~isempty(S.(f));
if ~on('table_id_field') && ~on('wide_by'), return, end
T = read_subject_table(S);
u = T.Properties.UserData;
if isstruct(u) && isfield(u, 'joined'), T = removevars(T, intersect(u.joined, T.Properties.VariableNames)); end
T.Properties.UserData = [];
f = [tempname '.csv'];
if nargin > 1 && ~isempty(folder)
    if ~isfolder(folder), mkdir(folder); end
    f = fullfile(folder, 'subject_table_used.csv');
else
    c = onCleanup(@() delete(f));                 % removed when the function ends
end
writetable(T, f);
fp = hash_text(sprintf('%s\ntable_id_field=%s\nwide_by=%s', fileread(f), char(setting(S, 'table_id_field')), ...
    char(setting(S, 'wide_by'))));
if nargin > 1 && ~isempty(folder)
    fprintf(['Subject table used, one row per recording (S.table_id_field = ''%s'', S.wide_by = ''%s''): %s, ' ...
        'fingerprint %s\n'], setting(S, 'table_id_field'), setting(S, 'wide_by'), f, fp);
end
end

function v = setting(S, name)
v = '';
if isfield(S, name), v = char(S.(name)); end
end
