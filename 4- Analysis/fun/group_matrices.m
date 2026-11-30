function group_matrices(S, D, k, T, nodes, file)
%GROUP_MATRICES Figure: the mean connectivity matrix of every group, regions ordered by network.
%   group_matrices(S, D, k, T, nodes, file) for measure k of D (load_static),
%   the groups of S.groups (D.group), one panel each on a common colour
%   scale, and for each comparison of S.comparisons the difference of its
%   group means (A - B; a paired comparison: the mean within-subject
%   difference over the pairs; a change comparison: the difference of the
%   groups' mean changes). Networks (network_assignment) are outlined.
%   Recordings whose matrix of this measure is NaN (stage 1 could not
%   compute it, e.g. the symmetric orthogonalisation with fewer
%   independent signals than regions, or no window of the measure's
%   length in any piece of the recording) are left out, as in the tests:
%   n in each title counts the recordings drawn (and the subjects, when a
%   group holds several recordings of a subject: pair_by of a comparison).
%   Colour bars: the measure for the groups, its difference A - B for the
%   comparisons. Without any, no figure, and a warning.
n = numel(D.roi_labels);
nr = numel(D.ids);
W = reshape(D.conn(k, :, :, :), n, n, nr);
low = tril(true(n), -1);
Wl = reshape(W, n * n, nr);
has = any(isfinite(Wl(low(:), :)), 1)';                      % recordings with this measure
[lab, nets] = network_assignment(nodes);
order = 1:n;
if ~isempty(nets)
    [~, g] = ismember(lab, [nets; "Other"]);
    [~, order] = sort(g);
end
panels = {};  titles = {};  kinds = [];  bars = {};
for g = 1:numel(S.groups)
    in = D.group(:) == g & has;
    if ~any(in), continue; end
    panels{end + 1} = mean(W(:, :, in), 3, 'omitnan'); %#ok<AGROW>
    titles{end + 1} = sprintf('%s (%s)', S.groups{g}, count_text(S, T, in)); %#ok<AGROW>
    kinds(end + 1) = 1; %#ok<AGROW>
    bars{end + 1} = D.measures{k}; %#ok<AGROW>
end
for c = 1:numel(S.comparisons)
    cmp = S.comparisons(c);
    if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by)   % paired or change: the units' differences
        [~, U] = evalc('comparison_units(T, cmp, '''', S.id_column)');
        ok = has(U.row1) & has(U.row0);
        Wd = W(:, :, U.row1(ok)) - W(:, :, U.row0(ok));
        if strcmp(U.kind, 'paired')                % the mean within-subject difference A - B
            if nnz(ok) < 2, continue; end
            panels{end + 1} = mean(Wd, 3, 'omitnan'); %#ok<AGROW>
            titles{end + 1} = sprintf('%s (%d pairs)', cmp.name, nnz(ok)); %#ok<AGROW>
            bars{end + 1} = 'mean difference A - B'; %#ok<AGROW>
        else                                       % the groups' mean changes, A - B
            a = U.isA(ok);
            if nnz(a) < 2 || nnz(~a) < 2, continue; end
            panels{end + 1} = mean(Wd(:, :, a), 3, 'omitnan') - mean(Wd(:, :, ~a), 3, 'omitnan'); %#ok<AGROW>
            name = string(cmp.name);
            if ~contains(lower(name), "change"), name = name + " (change)"; end   % not twice
            titles{end + 1} = sprintf('%s (n = %d, %d)', name, nnz(a), nnz(~a)); %#ok<AGROW>
            bars{end + 1} = 'difference of the mean changes, A - B'; %#ok<AGROW>
        end
        kinds(end + 1) = 2; %#ok<AGROW>
        continue
    end
    a = select_subjects(T, cmp.A);
    b = select_subjects(T, cmp.B);
    if any(a & b), error('group_matrices:comparison', '%s: subjects in both groups', cmp.name); end
    a = a(:) & has;  b = b(:) & has;
    if nnz(a) < 2 || nnz(b) < 2, continue; end
    panels{end + 1} = mean(W(:, :, a), 3, 'omitnan') - mean(W(:, :, b), 3, 'omitnan'); %#ok<AGROW>
    titles{end + 1} = sprintf('%s (n = %d, %d)', cmp.name, nnz(a), nnz(b)); %#ok<AGROW>
    bars{end + 1} = 'difference of the means, A - B'; %#ok<AGROW>
    kinds(end + 1) = 2; %#ok<AGROW>
end
v = cellfun(@(P) P(low), panels(kinds == 1), 'UniformOutput', false);
v = vertcat(v{:});
lim1 = [min(v, [], 'omitnan'), max(v, [], 'omitnan')];
if ~any(kinds == 1) || any(~isfinite(lim1))
    warning('group_matrices:no_values', 'Group matrices of %s: no recording of the groups has this measure; no figure', ...
        D.measures{k});
    return
end
if diff(lim1) == 0, lim1 = lim1 + [-1 1]; end
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 400 * numel(panels) 400]);
tl = tiledlayout(fig, 1, numel(panels), 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:numel(panels)
    ax = nexttile(tl);
    P = panels{p}(order, order);
    P(1:n + 1:end) = NaN;
    if kinds(p) == 1
        h = imagesc(ax, P, lim1);
        colormap(ax, parula(256));
    else
        lim = max(abs(P(:)), [], 'omitnan');
        if ~(lim > 0), lim = 1; end
        h = imagesc(ax, P, [-lim lim]);
        colormap(ax, diverging_map());
    end
    set(h, 'AlphaData', ~isnan(P));
    axis(ax, 'square');
    cb = colorbar(ax);
    cb.Label.String = bars{p};
    cb.Label.Interpreter = 'none';
    title(ax, titles{p}, 'Interpreter', 'none');
    if ~isempty(nets)
        hold(ax, 'on');
        lg = lab(order);
        for a = 1:numel(nets)
            m = find(lg == nets(a));
            if isempty(m), continue; end
            rectangle(ax, 'Position', [m(1) - 0.5, m(1) - 0.5, numel(m), numel(m)], 'EdgeColor', [0.2 0.2 0.2]);
        end
        centre = arrayfun(@(x) mean(find(lg == x)), nets);
        ok = ~isnan(centre);
        set(ax, 'XTick', centre(ok), 'XTickLabel', nets(ok), 'YTick', centre(ok), 'YTickLabel', nets(ok), 'FontSize', 7);
    else
        set(ax, 'XTick', [], 'YTick', []);
    end
end
hz = unique(D.band_hz, 'rows');
band = sprintf('%.4g-%.4g Hz', hz(1, 1), hz(1, 2));
if size(hz, 1) > 1, band = 'individual bands'; end
title(tl, sprintf('%s, %s', D.measures{k}, band), 'Interpreter', 'none');
exportgraphics(fig, file);
close(fig);
end

function s = count_text(S, T, in)
% 'n = 20', or 'n = 40 recordings of 20 subjects' when a subject has
% several recordings among IN (the subject columns: pair_by of the
% comparisons)
s = sprintf('n = %d', nnz(in));
for c = S.comparisons(:)'
    if ~isfield(c, 'pair_by') || isempty(c.pair_by) || ~ismember(c.pair_by, T.Properties.VariableNames), continue; end
    v = strtrim(string(T.(c.pair_by)(in)));
    m = numel(unique(v(~ismissing(v) & v ~= "")));
    if m < nnz(in), s = sprintf('n = %d recordings of %d subjects', nnz(in), m); return; end
end
end

function m = diverging_map()
% blue - white - red, 256 steps
t = linspace(0, 1, 128)';
blue = [0.13 0.40 0.67];  red = [0.70 0.09 0.17];
m = [blue + t * (1 - blue); 1 - t * (1 - red)];
end
