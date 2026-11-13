function note = group_counts(S, names, lost, what)
%GROUP_COUNTS Recordings lost per group, and a warning when groups lose unequally.
%   note = group_counts(S, names, lost, what): names, the recordings (file
%   names without extension); lost, true for those left out (a failed
%   recording, no individual alpha frequency, ...); what, the reason in a
%   few words. Prints, per group of S.groups, the recordings left out of
%   those of the group ("control 2 of 31 (6%), patient 7 of 32 (22%)"),
%   and warns (group_counts:unequal) when the share left out differs
%   between two groups by Fisher's exact test (p < 0.05): the groups then
%   differ in who is analysed, which can bias their comparison. Groups from
%   the subject table (get_subject_groups); without one, or when it cannot
%   be read, nothing ('' returned).
note = '';
if ~any(lost) || isempty(S.groups), return; end
try
    [~, grp] = get_subject_groups(S, names);
catch
    return
end
lost = logical(lost(:));
parts = strings(1, numel(S.groups));
n = zeros(numel(S.groups), 2);                     % kept, lost
for g = 1:numel(S.groups)
    n(g, :) = [nnz(grp == g & ~lost), nnz(grp == g & lost)];
    parts(g) = sprintf('%s %d of %d (%.0f%%)', S.groups{g}, n(g, 2), sum(n(g, :)), 100 * n(g, 2) / max(1, sum(n(g, :))));
end
note = sprintf('%s, per group: %s', what, strjoin(parts, ', '));
fprintf('%s\n', note);
for a = 1:numel(S.groups) - 1
    for b = a + 1:numel(S.groups)
        x = n([a b], :);
        if any(sum(x, 2) == 0), continue; end
        [~, p] = fishertest(x);
        if p < 0.05
            warning('group_counts:unequal', ['%s: %s and %s lose different shares of their recordings ' ...
                '(Fisher''s exact p = %.3g): the groups differ in who is analysed, which can bias their ' ...
                'comparison (%s)'], what, S.groups{a}, S.groups{b}, p, note);
        end
    end
end
end
