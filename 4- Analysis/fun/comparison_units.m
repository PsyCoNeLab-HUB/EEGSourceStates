function U = comparison_units(T, cmp, blocks, id_column)
%COMPARISON_UNITS The units of one comparison: recordings, pairs of recordings, or subjects' changes.
%   U = comparison_units(T, cmp) with T the subject table rows of the
%   recordings (one row per recording, in the order of the data) and cmp
%   one element of S.comparisons:
%   - a group comparison (no pair_by): the recordings of A and of B
%     (select_subjects), as before 1.5.0. U.kind 'groups', U.rows (the
%     recordings of either group, in table order) and U.isA (per unit);
%   - a paired comparison (pair_by, the column naming each recording's
%     subject): the recordings of A and B matched by subject. U.kind
%     'paired', U.row1 (A) and U.row0 (B), one per pair; the effect is A - B
%     within each subject;
%   - a group x change comparison (pair_by and change = {C1, C0}): each
%     subject's change from its C0 recording to its C1 recording (C1, C0
%     conditions as for A and B), compared between the subjects of group A
%     and of group B (the interaction of group and condition of a 2 x 2
%     mixed design). U.kind 'change', U.row1 (C1) and U.row0 (C0) per
%     subject, U.isA.
%   U.subject (the subject of each unit; the recording's ID for groups),
%   U.unpaired: subjects with a recording on one side only, left out
%   (paired and change; a note names them), U.n_units.
%   U = comparison_units(T, cmp, blocks), blocks the exchangeability-block
%   column (S.exchangeability_blocks, '' = none): U.blocks, each unit's
%   block (of the recording; of the subject's C1 recording for change,
%   which must be in the C0 recording's block too); [] for paired
%   comparisons (the subject is the block: its two recordings are flipped)
%   and without blocks. A recording without a block value is an error.
%   U = comparison_units(T, cmp, blocks, id_column): the IDs in messages
%   and U.subject of group comparisons from that column (S.id_column; the
%   table's first column without it, or when T does not have it).
%   Errors, before anything is tested: a recording in both A and B (or in
%   both C1 and C0), a subject with two recordings on one side, a subject
%   in both groups of a change comparison, a missing pair_by column.
if nargin < 3, blocks = ''; end
if nargin < 4 || isempty(id_column) || ~ismember(id_column, T.Properties.VariableNames)
    id_column = T.Properties.VariableNames{1};
end
T.Properties.UserData = struct('id_column', id_column);
U = struct('kind', 'groups', 'name', string(cmp.name), 'rows', [], 'isA', [], 'row1', [], 'row0', [], ...
    'subject', strings(0, 1), 'unpaired', strings(0, 1), 'n_units', 0, 'blocks', []);
inA = select_subjects(T, cmp.A);
inB = select_subjects(T, cmp.B);
pair = isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by);
change = pair && isfield(cmp, 'change') && ~isempty(cmp.change);
if ~change && any(inA & inB)
    error('comparison_units:both', '%s: recordings in both A and B: %s', cmp.name, ids_of(T, inA & inB));
end
if ~pair
    U.rows = find(inA | inB);
    U.isA = inA(U.rows);
    U.subject = row_ids(T, U.rows);
    U.n_units = numel(U.rows);
    U.blocks = block_labels(T, blocks, U.rows, cmp.name);
    return
end
if ~ismember(cmp.pair_by, T.Properties.VariableNames)
    error('comparison_units:pair_by', '%s: pair_by column %s is not in the subject table (columns: %s)', ...
        cmp.name, cmp.pair_by, strjoin(T.Properties.VariableNames, ', '));
end
sub = strtrim(string(T.(cmp.pair_by)));
sub(ismissing(sub)) = "";
if ~change
    U.kind = 'paired';
    [U.row1, U.row0, U.subject, U.unpaired] = match_pairs(T, sub, inA & sub ~= "", inB & sub ~= "", cmp.name, 'A', 'B');
    U.n_units = numel(U.row1);
    return
end
U.kind = 'change';
c1 = select_subjects(T, cmp.change{1});
c0 = select_subjects(T, cmp.change{2});
if any(c1 & c0)
    error('comparison_units:both', '%s: recordings in both conditions of change: %s', cmp.name, ids_of(T, c1 & c0));
end
both = intersect(sub(inA & sub ~= ""), sub(inB & sub ~= ""));
if ~isempty(both)
    error('comparison_units:groups', '%s: subjects in both groups A and B: %s', cmp.name, strjoin(both, ', '));
end
[a1, a0, sa, ua] = match_pairs(T, sub, inA & c1 & sub ~= "", inA & c0 & sub ~= "", cmp.name, 'A and change{1}', 'A and change{2}');
[b1, b0, sb, ub] = match_pairs(T, sub, inB & c1 & sub ~= "", inB & c0 & sub ~= "", cmp.name, 'B and change{1}', 'B and change{2}');
U.row1 = [a1; b1];  U.row0 = [a0; b0];
U.isA = [true(numel(a1), 1); false(numel(b1), 1)];
U.subject = [sa; sb];
U.unpaired = [ua; ub];
U.n_units = numel(U.row1);
U.blocks = block_labels(T, blocks, U.row1, cmp.name);
if ~isempty(U.blocks)
    b0 = block_labels(T, blocks, U.row0, cmp.name);
    if any(U.blocks ~= b0)
        error('comparison_units:blocks', '%s: subjects whose two recordings are in different blocks (%s): %s', ...
            cmp.name, blocks, strjoin(U.subject(U.blocks ~= b0), ', '));
    end
end
end

function [r1, r0, s, unpaired] = match_pairs(T, sub, in1, in0, name, side1, side0)
% the rows of each subject on side 1 and side 0 (one each), in the order of
% the subjects' first recordings on side 1; those on one side only
for side = {in1, side1; in0, side0}'
    s_ = sub(side{1});
    [u, ~, j] = unique(s_);
    dup = u(accumarray(j, 1) > 1);
    if ~isempty(dup)
        error('comparison_units:duplicate', ['%s: subjects with more than one recording in %s: %s (the ' ...
            'conditions must select one recording per subject and side)'], name, side{2}, strjoin(dup, ', '));
    end
end
i1 = find(in1);  i0 = find(in0);
[s, a, b] = intersect(sub(i1), sub(i0), 'stable');
r1 = i1(a);  r0 = i0(b);
unpaired = setxor(sub(i1), sub(i0));
unpaired = unpaired(:);
s = s(:);  r1 = r1(:);  r0 = r0(:);
if ~isempty(unpaired)
    fprintf('%s: %d subject(s) without a recording on both sides, left out: %s\n', name, numel(unpaired), ...
        strjoin(unpaired, ', '));
end
end

function b = block_labels(T, col, rows, name)
% the block of each row (numbers 1..), [] without blocks
b = [];
if isempty(col), return; end
if ~ismember(col, T.Properties.VariableNames)
    error('comparison_units:blocks', 'S.exchangeability_blocks: column %s is not in the subject table', col);
end
v = strtrim(string(T.(col)(rows)));
bad = ismissing(v) | v == "";
if any(bad)
    error('comparison_units:blocks', '%s: recordings without an exchangeability block (column %s): %s', name, col, ...
        strjoin(row_ids(T, rows(bad)), ', '));
end
[~, ~, b] = unique(v);
end

function s = row_ids(T, rows)
s = string(T.(T.Properties.UserData.id_column)(rows));
end

function s = ids_of(T, m)
s = strjoin(row_ids(T, find(m)), ', ');
end
