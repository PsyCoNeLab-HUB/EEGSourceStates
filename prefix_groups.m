function group = prefix_groups(ids, groups)
%PREFIX_GROUPS Group of each subject ID from the start of the ID (S.group_column empty).
%   group = prefix_groups(ids, groups): index into groups (S.groups) of the
%   longest group name that the ID starts with, case ignored; 0 when none
%   does. With groups {'C', 'CHR'}, CHR_01 is in CHR and C_01 in C (the
%   first name that matches would put both in C). With a single group
%   that no ID starts with, every ID is in it (S.groups = {'all'}, or
%   S.groups left empty, which check_settings reads as {'all'}: one group of
%   all the recordings, e.g. without a subject table). Used by every step that
%   takes the groups from the IDs (get_subject_groups, read_subject_table,
%   check_subject_table, the statistics).
ids = string(ids(:));
groups = string(groups(:));
group = zeros(numel(ids), 1);
best = zeros(numel(ids), 1);
for k = 1:numel(groups)
    hit = startsWith(ids, groups(k), 'IgnoreCase', true) & strlength(groups(k)) > best;
    group(hit) = k;
    best(hit) = strlength(groups(k));
end
if isscalar(groups) && ~any(group)                % one group, named by no ID: all of them
    group(:) = 1;
end
end
