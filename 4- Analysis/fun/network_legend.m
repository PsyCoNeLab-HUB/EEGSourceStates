function ax = network_legend(fig, nets, edges, nodes, note)
%NETWORK_LEGEND Legend under a figure of connectograms or brain views: networks, edges, regions.
%   network_legend(fig, nets, edges, nodes, note) makes the figure FIG taller
%   and draws under what it holds:
%   - each network of NETS (the networks of one column of the network
%     table; "Other" last, as circular_graph places it): a dot of its colour
%     (network_colours), its abbreviation and its full name;
%   - EDGES: n x 2 cell {rgb, text}, a line of each edge colour and what it
%     means (edge_colours; empty: no edge key), then what a region's dot
%     size means;
%   - NODES: the network table rows of the regions (load_network_table):
%     with a short_label column, the key of the labels on the circle, each
%     abbreviation with the region's name in the atlas (empty: no key);
%   - NOTE: a line of text ('': none).
%   An edge item or the note wider than the figure is broken into lines.
%   Returns the legend's axes (pixels; drawn with the figure's other
%   content moved up, so nothing overlaps). Call it once the figure's other
%   content is drawn, before exporting it. Where the screen keeps the
%   figure from growing by the legend's height (Windows keeps a figure
%   within the screen), the content is made smaller to fit above it. Where
%   MATLAB measures no text (Linux without a display), the widths are
%   estimated from the characters and the font size.
if nargin < 3, edges = {}; end
if nargin < 4, nodes = []; end
if nargin < 5, note = ''; end
nets = unique(network_labels(nets), 'stable');
nets = [nets(nets ~= "Other"); nets(nets == "Other")];
[col, full] = network_colours(nets);
W = fig.Position(3);
kids = fig.Children;
ax = axes(fig, 'Units', 'pixels', 'Position', [0 0 W 10], 'XLim', [0 W], 'YLim', [0 10], 'Visible', 'off');
hold(ax, 'on');
m = 16;                                               % side margin (pixels)
avail = W - 2 * m;
% networks: a dot and "ABBR  Full name"
lab = nets;
long = full ~= nets;
lab(long) = nets(long) + "  " + full(long);
lab(nets == "Other") = full(nets == "Other");         % "Other (no network)"
tN = gobjects(numel(nets), 1);
wN = zeros(numel(nets), 1);
for i = 1:numel(nets)
    tN(i) = text(ax, 0, 0, lab(i), 'FontSize', 8, 'Interpreter', 'none', 'VerticalAlignment', 'middle');
    wN(i) = 14 + width_of(tN(i)) + 18;
end
[rN, xN] = wrap(wN, avail);
% edges: a line and its meaning; then the dots' size
nE = size(edges, 1);
tE = gobjects(nE + (nE > 0), 1);
wE = zeros(nE + (nE > 0), 1);
lE = ones(nE + (nE > 0), 1);                          % lines of each item
for i = 1:nE
    tE(i) = text(ax, 0, 0, edges{i, 2}, 'FontSize', 7.5, 'Interpreter', 'none', 'VerticalAlignment', 'middle');
    lE(i) = fit_lines(tE(i), avail - 46);
    wE(i) = 28 + width_of(tE(i)) + 18;
end
if nE > 0
    tE(end) = text(ax, 0, 0, ['dot size: summed absolute weight of the region''s drawn edges, relative ' ...
        'within each panel'], 'FontSize', 7.5, 'Interpreter', 'none', 'VerticalAlignment', 'middle');
    lE(end) = fit_lines(tE(end), avail - 48);
    wE(end) = 30 + width_of(tE(end)) + 18;
end
[rE, xE] = wrap(wE, avail);
hRowE = arrayfun(@(r) max(lE(rE == r)), 1:max([rE; 0]))';   % each row of the edge key: its tallest item
% regions: "abbr  name", in columns, alphabetical down each column
K = region_key(nodes);
tR = gobjects(size(K, 1), 1);
wR = 0;
for i = 1:size(K, 1)
    tR(i) = text(ax, 0, 0, K(i, 1) + "  " + K(i, 2), 'FontSize', 6.5, 'Interpreter', 'none', ...
        'VerticalAlignment', 'middle');
    wR = max(wR, width_of(tR(i)));
end
nc = max(1, floor(avail / (wR + 14)));
nr = ceil(size(K, 1) / nc);
tNote = gobjects(0);
lT = 0;
if strlength(string(note)) > 0
    tNote = text(ax, 0, 0, note, 'FontSize', 7, 'FontAngle', 'italic', 'Interpreter', 'none', ...
        'VerticalAlignment', 'middle');
    lT = fit_lines(tNote, avail);
end
% heights (pixels), top to bottom
hN = 18;  hE = 17;  hR = 11;  hT = 14;  gap = 6;
H = gap + max([rN; 0]) * hN + (nE > 0) * (gap + sum(hRowE) * hE) + (nr > 0) * (gap + nr * hR) ...
    + (lT > 0) * (gap + lT * hT) + gap;
% the figure grows by H at the bottom; its content keeps its size and moves
% up above the legend. Where the screen keeps the figure smaller than
% asked (Windows keeps a figure within the screen's work area), the content
% is made smaller to fit in the height above the legend
h0 = fig.Position(4);
units = cell(numel(kids), 1);
prop = cell(numel(kids), 1);
pos = cell(numel(kids), 1);
for k = 1:numel(kids)
    if ~isprop(kids(k), 'Units'), continue; end
    units{k} = kids(k).Units;
    kids(k).Units = 'normalized';
    prop{k} = 'Position';
    if isprop(kids(k), 'OuterPosition'), prop{k} = 'OuterPosition'; end
    pos{k} = kids(k).(prop{k});                       % fractions of the height h0
end
fig.Position(4) = h0 + H;
drawnow;
h1 = fig.Position(4);                                 % h0 + H, or less where the screen caps it
hC = max(h1 - H, 1);                                  % the content's height, above the legend
for k = 1:numel(kids)
    if isempty(units{k}), continue; end
    q = pos{k};
    kids(k).(prop{k}) = [q(1), (q(2) * hC + H) / h1, q(3), q(4) * hC / h1];
    kids(k).Units = units{k};
end
ax.Position = [0 0 W H];
ax.YLim = [0 H];
y = H - gap;
for i = 1:numel(nets)                                  % networks
    yi = y - (rN(i) - 0.5) * hN;
    x = m + xN(i);
    plot(ax, x + 5, yi, 'o', 'MarkerSize', 7, 'MarkerFaceColor', col(i, :), 'MarkerEdgeColor', [0.2 0.2 0.2]);
    tN(i).Position = [x + 14, yi, 0];
end
y = y - max([rN; 0]) * hN;
if nE > 0                                             % edges and dot size
    y = y - gap;
    top = [0; cumsum(hRowE)] * hE;                    % each row's top below y
    for i = 1:nE
        yi = y - top(rE(i)) - hRowE(rE(i)) * hE / 2;
        x = m + xE(i);
        plot(ax, [x, x + 22], [yi, yi], '-', 'Color', edges{i, 1}, 'LineWidth', 2.2);
        tE(i).Position = [x + 28, yi, 0];
    end
    yi = y - top(rE(end)) - hRowE(rE(end)) * hE / 2;
    x = m + xE(end);
    plot(ax, x + 4, yi, 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerEdgeColor', [0.2 0.2 0.2]);
    plot(ax, x + 16, yi, 'o', 'MarkerSize', 8, 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerEdgeColor', [0.2 0.2 0.2]);
    tE(end).Position = [x + 30, yi, 0];
    y = y - sum(hRowE) * hE;
end
if nr > 0                                             % region key
    y = y - gap;
    for i = 1:size(K, 1)
        c = ceil(i / nr);  r = i - (c - 1) * nr;
        tR(i).Position = [m + (c - 1) * (wR + 14), y - (r - 0.5) * hR, 0];
    end
    y = y - nr * hR;
end
if lT > 0
    tNote.Position = [m, y - gap - lT * hT / 2, 0];
end
end

function n = fit_lines(t, maxw)
% the text of t broken at spaces into lines no wider than maxw pixels (a
% word longer than that keeps its own line); the number of lines
n = 1;
if width_of(t) <= maxw, return; end
words = split(strtrim(string(t.String)));
lines = strings(0, 1);
cur = words(1);
for k = 2:numel(words)
    t.String = cur + " " + words(k);
    if width_of(t) > maxw
        lines(end + 1, 1) = cur; %#ok<AGROW>
        cur = words(k);
    else
        cur = cur + " " + words(k);
    end
end
lines(end + 1, 1) = cur;
t.String = cellstr(lines);
n = numel(lines);
end

function w = width_of(t)
% the width of text t in pixels (the legend's axes are in pixels): its
% Extent, or, where MATLAB measures no text (Linux without a display: an
% Extent of about 0), an estimate from its longest line, 0.55 x the font
% size per character (measured on words of the legend: 0.38-0.52; "W" 0.95)
n = max([strlength(string(t.String)); 0]);
e = 0.55 * n * t.FontSize * get(groot, 'ScreenPixelsPerInch') / 72;
w = t.Extent(3);
if w < 0.1 * e, w = e; end
end

function [row, x] = wrap(w, avail)
% items of widths w in rows of at most avail pixels: each item's row and x
row = ones(numel(w), 1);  x = zeros(numel(w), 1);
r = 1;  pos = 0;
for i = 1:numel(w)
    if pos > 0 && pos + w(i) > avail
        r = r + 1;  pos = 0;
    end
    row(i) = r;  x(i) = pos;
    pos = pos + w(i);
end
end

function K = region_key(nodes)
% each label on the circle (short_label without its hemisphere prefix) and
% the region's name in the atlas (label without " L" / " R"), alphabetical;
% first the prefixes' meaning
K = strings(0, 2);
if ~istable(nodes) || ~ismember('short_label', nodes.Properties.VariableNames), return; end
s = strtrim(string(nodes.short_label));
a = regexprep(s, '^[lLrR]\.', '');
n = regexprep(strtrim(string(nodes.label)), '\s+[LR]$', '');
keep = a ~= n;
if ~any(keep), return; end
K = unique([a(keep), n(keep)], 'rows');
[~, o] = sort(lower(K(:, 1)));
K = K(o, :);
if any(startsWith(s, ["l.", "r."]))
    K = ["l. / r."  "left / right hemisphere"; K];
end
end
