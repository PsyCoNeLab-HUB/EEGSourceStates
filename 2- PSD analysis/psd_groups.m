function Gr = psd_groups(S, T, Lk)
%PSD_GROUPS The two groups of each comparison among a level's recordings (names, members, colours).
%   Gr = psd_groups(S, T, Lk) with T the subject table (read_subject_table)
%   and Lk a level of the PSD step (its recordings' ids, Lk.ids): per
%   comparison of S.comparisons ("A - B"), its name, the two group names,
%   their members (recordings x 2, select_subjects of cmp.A and cmp.B) and
%   colours (Okabe-Ito hues, one per group name across comparisons).
%   A paired comparison (pair_by, comparison_units): the recordings of A
%   and of B of the subjects with both (kind 'paired'; pairs, one row per
%   subject: its A and its B recording). A group x change comparison
%   (pair_by and change): four columns, each group in each condition
%   (change{1}, then change{2}; the condition's paler hue), of the
%   subjects with both recordings (kind 'change'; pairs: each subject's
%   change{1} and change{2} recordings; isA: the subject's group).
%   Group comparisons: kind 'groups', pairs empty. psd_group_g gives the
%   descriptive effect size of each kind.
%   Without a table or comparisons: all recordings as one group ("all").
%   Used by psd_figures, psd_region_check and psd_vertex_maps.
pal = [213 94 0; 0 114 178; 170 51 119; 0 158 115; 230 159 0; 86 180 233; 102 102 102] / 255;
n = numel(Lk.ids);
Gr = struct('name', {}, 'names', {}, 'in', {}, 'colours', {}, 'kind', {}, 'pairs', {}, 'isA', {});
if ~isempty(T) && ~isempty(S.comparisons)
    [ok, row] = ismember(string(Lk.ids), string(T.(S.id_column)));
    idx = find(ok);
    seen = strings(0);
    for cmp = S.comparisons(:)'
        names = split(string(cmp.name), " - ");
        if numel(names) ~= 2, names = string(cmp.name) + [" (A)"; " (B)"]; end
        col = zeros(2, 3);
        for j = 1:2
            c = find(seen == names(j), 1);
            if isempty(c), seen(end + 1) = names(j); c = numel(seen); end %#ok<AGROW>
            col(j, :) = pal(min(c, end), :);
        end
        kind = 'groups';  pairs = zeros(0, 2);  isA = false(0, 1);
        if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by)
            [~, U] = evalc('comparison_units(T(row(ok), :), cmp, '''', S.id_column)');
            kind = U.kind;
            pairs = [idx(U.row1(:)), idx(U.row0(:))];
            pairs = reshape(pairs, [], 2);
        end
        switch kind
            case 'paired'
                in = false(n, 2);
                in(pairs(:, 1), 1) = true;  in(pairs(:, 2), 2) = true;
            case 'change'
                isA = U.isA(:);
                in = false(n, 4);
                in(pairs(isA, 1), 1) = true;  in(pairs(isA, 2), 2) = true;
                in(pairs(~isA, 1), 3) = true;  in(pairs(~isA, 2), 4) = true;
                cond = [spec_label(cmp.change{1}), spec_label(cmp.change{2})];
                names = [names(1) + ", " + cond, names(2) + ", " + cond]';
                col = [col(1, :); pale(col(1, :)); col(2, :); pale(col(2, :))];
            otherwise
                in = false(n, 2);
                in(ok, 1) = select_subjects(T(row(ok), :), cmp.A);
                in(ok, 2) = select_subjects(T(row(ok), :), cmp.B);
        end
        Gr(end + 1) = struct('name', string(cmp.name), 'names', names(:)', 'in', in, 'colours', col, ...
            'kind', kind, 'pairs', pairs, 'isA', isA); %#ok<AGROW>
    end
end
if isempty(Gr)
    Gr = struct('name', "all recordings", 'names', "all", 'in', true(n, 1), 'colours', [0.3 0.3 0.3], ...
        'kind', 'groups', 'pairs', zeros(0, 2), 'isA', false(0, 1));
end
end

function c = pale(c)
% the paler hue of the second condition
c = c + 0.5 * (1 - c);
end

function s = spec_label(spec)
% a condition's values as text ({'time', '==', 'T1'} -> "T1")
spec = reshape(spec, [], 3);
v = strings(1, size(spec, 1));
for i = 1:size(spec, 1)
    x = spec{i, 3};
    if iscell(x), x = strjoin(string(x), "/"); end
    v(i) = string(x);
end
s = strjoin(v, " ");
end
