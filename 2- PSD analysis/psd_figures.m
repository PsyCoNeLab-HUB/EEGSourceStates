function psd_figures(S, L, stats, fig_dir)
%PSD_FIGURES Figures of the PSD analysis: group spectra, box plots, scalp and cortex maps, clusters.
%   psd_figures(S, L, stats, fig_dir) (run_psd_analysis, with S.figures).
%   The groups are those of each comparison of S.comparisons ("A - B":
%   names A and B), each name in the same colour in every figure; without
%   comparisons, all recordings together. Per level (sensor,
%   source_<inverse>):
%   spectra_<level>_<comparison>.png   each group's mean spectrum with its
%       95% CI (t over recordings): log10 PSD averaged over the channels or
%       regions, and the same above the 1/f fit (log10 PSD minus the
%       specparam aperiodic fit), the edges of S.psd.bands marked
%   boxplots_<level>_<measure>_<comparison>.png   the measure averaged over
%       the channels or regions, per band (or exponent, offset, alpha
%       frequency): box, each recording, n; Hedges' g in the title is
%       descriptive (the tests are per channel or region, in the maps).
%       A paired comparison: each subject's two recordings joined by a
%       line, g_av in the title; a group x change comparison: each group
%       in each condition, the g of the changes in the title (psd_group_g)
%   map_<level>_<measure>_<comparison>.png   the g of each channel's test
%       (Hedges' g; with S.covariates the adjusted g, perm_ancova_maxT)
%       (<measure> aperiodic_alpha: exponent, offset and alpha frequency)
%       (scalp map, FieldTrip's ft_plot_topo, interpolated inside the head)
%       or region (cortex: lateral and medial views of each hemisphere,
%       and the whole cortex from above and from below, L and R marked),
%       a row or panel per band, one colour scale per figure (blue: A < B,
%       red: A > B). Filled black dots: significant channel or region (p_bb <=
%       S.alpha); open circles: in a significant cluster (cluster_p_bb <=
%       S.alpha, psd_statistics). On the cortex the regions neither significant nor in a
%       significant cluster are paler
%   map_source_<inverse>_..._<comparison>.fig   the same cortex maps in 3-D,
%       one brain per band, to turn with the mouse in MATLAB (openfig, or
%       a double click on the file)
%   map_<level>_<measure>_<set>_<scale>.png   the same with partial r, for
%       the correlations with a significant channel, region or cluster
%   cluster_<level>_<n>.png   each significant cluster (clusters.csv, row
%       n): the mean of its channels or regions per group (comparisons), or
%       against the score (correlations), with its members named
%   within_family/   (S.figures_within_family) what is significant within
%       its family only, with a README.txt (within_family_note): the maps
%       above again, filled dots on the channels or regions with
%       p_maxT_family <= S.alpha and open circles on the clusters whose
%       cluster_p times the maps of their family (1 for a comparison, the
%       scales of a correlation set) is <= S.alpha (cluster_p_bb without
%       the F / R of the selection of families), when a map has such
%       channels, regions or clusters beyond its significant ones (a
%       correlation map also when nothing in it is significant), and the
%       cluster figures of the clusters significant within their family
%       only; the same file names. Exploratory: about S.alpha x F of the F
%       families reach it by chance
%   The log gets a line as each part is drawn (each level's spectra and box
%   plots, each measure's maps, the cluster figures: the files written and
%   the minutes they took) and the total, since drawing, above all the
%   cortex maps in 3-D, can take a while on a computer without a graphics
%   card.
if ~isfolder(fig_dir), mkdir(fig_dir); end
wf_dir = fullfile(fig_dir, 'within_family');
for f = [dir(fullfile(fig_dir, '*.png')); dir(fullfile(fig_dir, '*.fig')); dir(fullfile(wf_dir, '*.png')); ...
        dir(fullfile(wf_dir, '*.fig'))]'           % none left from an earlier run
    delete(fullfile(f.folder, f.name));
end
within = isfield(S, 'figures_within_family') && S.figures_within_family;
if within && ~isfolder(wf_dir), mkdir(wf_dir); end
o = S.psd;
T = [];
try
    T = read_subject_table(S);
catch
end
cmap = diverging_map();
fprintf(['PSD figures: %d level(s), in %s (a line as each part is drawn; the cortex maps, also saved in 3-D, ' ...
    'take longest)\n'], numel(L), fig_dir);
t_all = tic;  tp = tic;  nf = 0;                  % progress: the time and the files of the last line
dirs = {fig_dir, wf_dir};
for k = 1:numel(L)
    Gr = psd_groups(S, T, L(k));
    geo = cortex_geometry(S, L(k));
    for c = 1:numel(Gr)
        spectra_figure(L(k), Gr(c), o, fig_dir);
        for m = intersect({'absolute', 'relative', 'periodic'}, o.measures, 'stable')
            box_figure(L(k), Gr(c), m{1}, o, fig_dir);
        end
        if any(ismember({'aperiodic', 'alpha_frequency'}, o.measures))
            box_figure(L(k), Gr(c), 'other', o, fig_dir);
        end
    end
    [nf, tp] = progress(sprintf('%s: spectra and box plots', L(k).name), dirs, nf, tp);
    if isempty(stats.res), continue; end
    res = stats.res(strcmp({stats.res.level}, L(k).name));
    for m = map_measures(o)
        sel = res(strcmp({res.measure}, m{1}) | (strcmp(m{1}, 'other') & ismember({res.measure}, ...
            {'exponent', 'offset', 'alpha_frequency'})));
        if isempty(sel), continue; end
        for cmp = S.comparisons(:)'                   % group comparisons
            P = panels(sel, 'G', @(X) X.Comparison == string(cmp.name), 'g', S.alpha);
            if isempty(P), continue; end
            gname = map_g_name(S, cmp);
            ttl = sprintf('%s, %s: %s (%s)', L(k).name, map_title(m{1}), gname, cmp.name);
            file = sprintf('map_%s_%s_%s.png', L(k).name, map_file(m{1}), safe(cmp.name));
            map_figure(L(k), geo, P, cmap, ttl, gname, fullfile(fig_dir, file));
            if within && beyond(P)
                map_figure(L(k), geo, within_panels(P), cmap, ttl, gname, fullfile(wf_dir, file), true);
            end
        end
        tests = strings(0, 2);                        % correlations with something significant
        tests_w = strings(0, 2);                      % or significant within its family
        for r = sel(:)'
            X = r.C;
            if isempty(X) || height(X) == 0, continue; end
            hit = X.significant;
            if ismember('cluster_significant', X.Properties.VariableNames), hit = hit | X.cluster_significant; end
            tests = [tests; [X.CorrelationSet(hit), X.Scale(hit)]]; %#ok<AGROW>
            [u, c] = within_flags(X, 'C', S.alpha);
            tests_w = [tests_w; [X.CorrelationSet(u | c), X.Scale(u | c)]]; %#ok<AGROW>
        end
        if ~within, tests_w = strings(0, 2); end
        rname = 'r';
        if strcmpi(S.correlation_type, 'spearman'), rname = 'Spearman r'; end
        for t = unique([tests; tests_w], 'rows')'
            P = panels(sel, 'C', @(X) X.CorrelationSet == t(1) & X.Scale == t(2), 'r', S.alpha);
            ttl = sprintf('%s, %s: %s with %s (%s; partial with covariates)', L(k).name, map_title(m{1}), rname, ...
                t(2), t(1));
            file = sprintf('map_%s_%s_%s_%s.png', L(k).name, map_file(m{1}), safe(t(1)), safe(t(2)));
            if any(all(tests == t', 2))
                map_figure(L(k), geo, P, cmap, ttl, rname, fullfile(fig_dir, file));
            end
            if within && beyond(P)
                map_figure(L(k), geo, within_panels(P), cmap, ttl, rname, fullfile(wf_dir, file), true);
            end
        end
        [nf, tp] = progress(sprintf('%s: maps of %s', L(k).name, map_title(m{1})), dirs, nf, tp);
    end
    if isfield(stats, 'clusters') && height(stats.clusters)
        Cl = stats.clusters;
        here = Cl.level == string(L(k).name);
        cluster_figures(S, T, L(k), Gr, Cl, res, fig_dir, find(here & Cl.cluster_significant), false);
        if within
            w = here & ~Cl.cluster_significant & cluster_within_family(Cl, res, S.alpha);
            cluster_figures(S, T, L(k), Gr, Cl, res, wf_dir, find(w), true);
        end
        [nf, tp] = progress(sprintf('%s: cluster figures', L(k).name), dirs, nf, tp);
    end
end
fprintf('PSD figures: %d file(s) in %.1f min\n', nf, toc(t_all) / 60);
if within || isfolder(wf_dir)                     % its README.txt, or the folder removed when empty
    fams = table();
    if isfield(stats, 'families'), fams = stats.families; end
    kind = '';
    if within, kind = 'psd'; end
    within_family_note(wf_dir, kind, S.alpha, fams);
end
end

function [n, t] = progress(what, dirs, n, t)
% a line of the log as each part is drawn: the files written since the last
% line (.png and the 3-D .fig, in the figures folder and within_family) and
% the minutes they took
m = 0;
for d = dirs
    m = m + numel(dir(fullfile(d{1}, '*.png'))) + numel(dir(fullfile(d{1}, '*.fig')));
end
fprintf('  %s: %d file(s), %.1f min\n', what, m - n, toc(t) / 60);
n = m;  t = tic;
end


%% ===== spectra and box plots =====
function spectra_figure(Lk, g, o, fig_dir)
f = Lk.freq;
A = squeeze(mean(log10(double(Lk.pow)), 2, 'omitnan'));      % recordings x F
B = squeeze(mean(double(Lk.flat), 2, 'omitnan'));
if isvector(A), A = A(:)'; B = B(:)'; end
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1100 430]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
unit = 'microvolts^2/Hz';
if strcmp(Lk.level, 'source'), unit = 'a.u.'; end
ylab = {sprintf('log10 PSD (%s), mean of the %s', unit, unit_word(Lk.level)), ...
    'log10 PSD above the 1/f fit (specparam)'};
for p = 1:2
    ax = nexttile(tl);  hold(ax, 'on');
    if p == 1, Y = A; else, Y = B; end
    h = gobjects(0);  lab = strings(0);
    for j = 1:size(g.in, 2)
        y = Y(g.in(:, j), :);
        y = y(all(~isnan(y(:, ~all(isnan(y), 1))), 2), :);
        nn = size(y, 1);
        if nn == 0, continue; end
        m = mean(y, 1, 'omitnan');
        if nn > 1
            ci = tinv(0.975, nn - 1) * std(y, 0, 1, 'omitnan') / sqrt(nn);
            ok = ~isnan(m);
            fill(ax, [f(ok), fliplr(f(ok))], [m(ok) - ci(ok), fliplr(m(ok) + ci(ok))], g.colours(j, :), ...
                'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
        h(end + 1) = plot(ax, f, m, '-', 'Color', g.colours(j, :), 'LineWidth', 1.5); %#ok<AGROW>
        lab(end + 1) = sprintf('%s (n = %d)', g.names(j), nn); %#ok<AGROW>
    end
    band_marks(ax, o, Lk);
    xlim(ax, [f(1), f(end)]);
    xlabel(ax, 'Frequency (Hz)');  ylabel(ax, ylab{p});
    if p == 2, yline(ax, 0, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off'); end
    legend(ax, h, lab, 'Location', 'northeast', 'Interpreter', 'none');
    box(ax, 'on');
end
title(tl, sprintf('%s: mean spectra and 95%% CI (%s)', Lk.name, g.name), 'Interpreter', 'none');
exportgraphics(fig, fullfile(fig_dir, sprintf('spectra_%s_%s.png', Lk.name, safe(g.name))), 'Resolution', 150);
close(fig);
end

function band_marks(ax, o, Lk)
% the fixed edges of the bands (anchored bands: the median of their edges)
% as dotted lines; the names of the bands that no other band contains
e = squeeze(median(Lk.M.edges, 1, 'omitnan'));
if isvector(e), e = reshape(e, [], 2); end
for x = unique(e(~isnan(e)))'
    xline(ax, x, ':', 'Color', [0.55 0.55 0.55], 'HandleVisibility', 'off');
end
yl = ylim(ax);
for b = 1:size(e, 1)
    inside = e(:, 1) <= e(b, 1) & e(:, 2) >= e(b, 2) & (1:size(e, 1))' ~= b;
    if any(inside) || any(isnan(e(b, :))), continue; end
    text(ax, mean(e(b, :)), yl(2), o.bands(b).name, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'FontSize', 8, 'Color', [0.35 0.35 0.35], 'Interpreter', 'none');
end
end

function box_figure(Lk, g, m, o, fig_dir)
if strcmp(m, 'other')
    names = {};
    if ismember('aperiodic', o.measures), names = {'exponent', 'offset'}; end
    if ismember('alpha_frequency', o.measures), names{end + 1} = 'alpha_frequency'; end
    Y = cellfun(@(x) mean(Lk.M.(x), 2, 'omitnan'), names, 'UniformOutput', false);
    ylab = strrep(names, '_', ' ');
    file = sprintf('boxplots_%s_aperiodic_alpha_%s.png', Lk.name, safe(g.name));
else
    names = {o.bands.name};
    Y = arrayfun(@(b) mean(Lk.M.(m)(:, :, b), 2, 'omitnan'), 1:numel(names), 'UniformOutput', false);
    ylab = repmat({measure_label(m, Lk.level)}, 1, numel(names));
    file = sprintf('boxplots_%s_%s_%s.png', Lk.name, m, safe(g.name));
end
np = numel(names);
nc = min(np, 4);  nr = ceil(np / nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 300 * nc, 300 * nr]);
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:np
    ax = nexttile(tl);  hold(ax, 'on');
    y = Y{p};
    xt = draw_groups(ax, g, y, 14);
    set(ax, 'XTick', 1:size(g.in, 2), 'XTickLabel', xt, 'TickLabelInterpreter', 'none', 'FontSize', 8);
    xlim(ax, [0.4, size(g.in, 2) + 0.6]);
    ylabel(ax, ylab{p}, 'Interpreter', 'none');
    t = strrep(names{p}, '_', ' ');
    if size(g.in, 2) == 2 || ~strcmp(g.kind, 'groups')
        t = sprintf('%s: %s = %.2f', t, g_word(g), psd_group_g(g, y));   % A - B, as the tests
    end
    title(ax, t, 'Interpreter', 'none', 'FontSize', 9);
    box(ax, 'on');
end
title(tl, sprintf('%s, mean of the %s (%s); g descriptive, tests per %s in the maps', Lk.name, ...
    unit_word(Lk.level), g.name, unit_word(Lk.level, 1)), 'Interpreter', 'none', 'FontSize', 10);
exportgraphics(fig, fullfile(fig_dir, file), 'Resolution', 150);
close(fig);
end

%% ===== maps =====
function ms = map_measures(o)
ms = intersect({'absolute', 'relative', 'periodic'}, o.measures, 'stable');
if any(ismember({'aperiodic', 'alpha_frequency'}, o.measures)), ms{end + 1} = 'other'; end
end

function s = map_title(m)
s = m;
if strcmp(m, 'other'), s = 'exponent, offset, alpha frequency'; end
end

function s = map_file(m)
s = m;
if strcmp(m, 'other'), s = 'aperiodic_alpha'; end
end

function P = panels(sel, kind, pick, col, alpha)
% one panel per family of sel: values (col: g or r), significant units,
% members of significant clusters, and the same significant within their
% family (within_flags: wsig, wclu)
P = struct('title', {}, 'val', {}, 'sig', {}, 'clu', {}, 'wsig', {}, 'wclu', {});
for r = sel(:)'
    X = r.(kind);
    if isempty(X) || height(X) == 0, continue; end
    [u, cw] = within_flags(X, kind, alpha);       % on the whole table: a correlation set's maps (scales)
    in = pick(X);
    X = X(in, :);  u = u(in);  cw = cw(in);
    if height(X) == 0, continue; end
    K = max(X.state);
    v = nan(K, 1);  s = false(K, 1);  c = false(K, 1);  ws = false(K, 1);  wc = false(K, 1);
    v(X.state) = X.(col);
    s(X.state) = X.significant;
    if ismember('cluster_significant', X.Properties.VariableNames), c(X.state) = X.cluster_significant; end
    ws(X.state) = u;  wc(X.state) = cw;
    t = r.band;
    if isempty(t), t = r.measure; end
    P(end + 1) = struct('title', strrep(t, '_', ' '), 'val', v, 'sig', s, 'clu', c, 'wsig', ws, 'wclu', wc); %#ok<AGROW>
end
end

function [u, c] = within_flags(X, kind, alpha)
% significant within the family: a channel or region with p_maxT_family <=
% alpha; a member of a cluster whose cluster_p times the maps of its family
% (1 for a comparison; for a correlation set, its scales, as psd_statistics
% counts them) is <= alpha: cluster_p_bb without the F / R of the
% selection of families. Both include the significant ones
u = false(height(X), 1);  c = false(height(X), 1);
if ismember('p_maxT_family', X.Properties.VariableNames), u = X.p_maxT_family <= alpha; end
if ~all(ismember({'cluster', 'cluster_p'}, X.Properties.VariableNames)), return; end
nm = ones(height(X), 1);
if kind == "C"
    for s = unique(X.CorrelationSet)'
        in = X.CorrelationSet == s;
        nm(in) = numel(unique(X.Scale(in)));
    end
end
c = X.cluster > 0 & min(1, X.cluster_p .* nm) <= alpha;
end

function tf = beyond(P)
% within the family, a unit or cluster member that is not significant
tf = false;
for p = 1:numel(P)
    tf = tf || any(P(p).wsig & ~P(p).sig) || any(P(p).wclu & ~P(p).clu);
end
end

function P = within_panels(P)
% the panels with the marks of what is significant within its family
for p = 1:numel(P)
    P(p).sig = P(p).wsig;  P(p).clu = P(p).wclu;
end
end

function w = cluster_within_family(Cl, res, alpha)
% the clusters of clusters.csv significant within their family: cluster_p
% times the maps of the family (as within_flags) <= alpha
w = false(height(Cl), 1);
for i = 1:height(Cl)
    nm = 1;
    if Cl.kind(i) == "correlation"
        r = res(strcmp({res.family}, Cl.family(i)));
        if isempty(r) || isempty(r(1).C), continue; end
        X = r(1).C;
        nm = numel(unique(X.Scale(X.CorrelationSet == Cl.test(i))));
    end
    w(i) = min(1, Cl.cluster_p(i) * nm) <= alpha;
end
end

function map_figure(Lk, geo, P, cmap, ttl, clabel, file, within)
% within: the marks are what is significant within its family only (within_panels)
if nargin < 8, within = false; end
K = numel(Lk.units);
for p = 1:numel(P)                                    % every unit (one never tested: NaN)
    for f = {'val', 'sig', 'clu'}
        x = P(p).(f{1});
        if numel(x) < K
            if islogical(x), x(end + 1:K) = false; else, x(end + 1:K) = NaN; end
        end
        P(p).(f{1}) = x(:);
    end
end
m = max(abs(vertcat(P.val)), [], 'omitnan');
if isempty(m) || ~(m > 0), m = 1; end
clim = [-m m];
np = numel(P);
if strcmp(geo.level, 'sensor')
    nc = min(np, 4);  nr = ceil(np / nc);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 280 * nc + 80, 290 * nr + 40]);
    tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    for p = 1:np
        ax = nexttile(tl);
        topo(ax, geo, P(p), clim, cmap);
        title(ax, P(p).title, 'Interpreter', 'none', 'FontSize', 9);
    end
else
    views = {'left lateral', 'left medial', 'right medial', 'right lateral', 'dorsal', 'ventral'};
    names = [views(1:4), {'dorsal (L | R)', 'ventral (R | L)'}];   % from below the left is on the right
    nv = numel(views);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 nv * 215 + 80, 190 * np + 50]);
    tl = tiledlayout(fig, np, nv, 'TileSpacing', 'tight', 'Padding', 'compact');
    for p = 1:np
        for v = 1:nv
            ax = nexttile(tl);
            cortex_view(ax, geo, P(p), clim, cmap, views{v});
            if v == 1
                text(ax, 0, 1.02, P(p).title, 'Units', 'normalized', 'FontSize', 9, 'FontWeight', 'bold', ...
                    'Interpreter', 'none', 'VerticalAlignment', 'bottom');
            end
            if p == 1, title(ax, names{v}, 'FontSize', 8, 'FontWeight', 'normal'); end
        end
    end
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = clabel;
title(tl, {strrep(ttl, '_', '\_'), mark_note(within)}, 'FontSize', 10, 'Interpreter', 'tex');
exportgraphics(fig, file, 'Resolution', 150);
close(fig);
if ~strcmp(geo.level, 'sensor'), cortex_3d(geo, P, cmap, clim, ttl, clabel, strrep(file, '.png', '.fig'), within); end
end

function s = mark_note(within)
% the line under a map's title that says what its marks are
if within
    s = ['significant within its family only, exploratory: filled dot p_{maxT family} \leq \alpha; ' ...
        'open circle: cluster p \times maps \leq \alpha'];
else
    s = 'filled dot: significant (p_{bb} \leq \alpha); open circle: in a significant cluster';
end
end

function cortex_3d(geo, P, cmap, clim, ttl, clabel, file, within)
% the cortex maps in 3-D, one brain per band, saved as a MATLAB figure that
% opens visible and can be turned with the mouse
np = numel(P);
nc = min(np, 4);  nr = ceil(np / nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 330 * nc + 90, 300 * nr + 70], ...
    'Name', ttl, 'NumberTitle', 'off');
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:np
    ax = nexttile(tl);
    cortex_view(ax, geo, P(p), clim, cmap, '3d');
    title(ax, P(p).title, 'Interpreter', 'none', 'FontSize', 10);
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = clabel;
title(tl, {strrep(ttl, '_', '\_'), [mark_note(within) '. Turn a brain with the mouse']}, 'FontSize', 10, ...
    'Interpreter', 'tex');
set(fig, 'CreateFcn', ['set(gcbo, ''Visible'', ''on''); r = rotate3d(gcbo); ' ...   % when opened: visible,
    'r.ActionPostCallback = @(~, e) camlight(findobj(e.Axes, ''Type'', ''light''), ''headlight''); ' ...   % turned
    'r.Enable = ''on''; clear r']);                   % with the mouse, the light following the camera
savefig(fig, file);                                % ('compact': no effect from R2026a, which warns)
close(fig);
end

function topo(ax, geo, P, clim, cmap)
hold(ax, 'on');
lay = geo.lay;
ok = ~isnan(P.val);
if nnz(ok) >= 3
    axes(ax); %#ok<LAXES>                          % ft_plot_topo draws in the current axes
    ft_plot_topo(geo.xy(ok, 1), geo.xy(ok, 2), P.val(ok), 'mask', lay.mask, 'outline', lay.outline, ...
        'interplim', 'mask', 'gridscale', 120, 'clim', clim, 'parent', ax);
end
for i = 1:numel(lay.outline)
    plot(ax, lay.outline{i}(:, 1), lay.outline{i}(:, 2), 'k-', 'LineWidth', 1);
end
plot(ax, geo.xy(:, 1), geo.xy(:, 2), '.', 'Color', [0.25 0.25 0.25], 'MarkerSize', 4);
c = P.clu & ~P.sig;
plot(ax, geo.xy(c, 1), geo.xy(c, 2), 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'none', 'MarkerSize', 5, ...
    'LineWidth', 0.9);
plot(ax, geo.xy(P.sig, 1), geo.xy(P.sig, 2), 'o', 'MarkerEdgeColor', 'w', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
colormap(ax, cmap);
caxis(ax, clim); %#ok<CAXIS>
axis(ax, 'equal', 'off');
end

function cmap = diverging_map()
% blue - white - red (ColorBrewer RdBu, 11 classes, interpolated)
k = [5 48 97; 33 102 172; 67 147 195; 146 197 222; 209 229 240; 247 247 247; 253 219 199; 244 165 130; ...
    214 96 77; 178 24 43; 103 0 31] / 255;
cmap = interp1(linspace(0, 1, size(k, 1)), k, linspace(0, 1, 256));
end

%% ===== clusters =====
function cluster_figures(S, T, Lk, Gr, Cl, res, fig_dir, rows, within)
% the clusters of rows (rows of clusters.csv); within: significant within
% their family only (a line of the title says so)
for i = rows(:)'
    units = split(Cl.units(i), "; ");          % names may hold spaces (regions)
    in = ismember(lower(string(Lk.units)), lower(units));
    b = find(strcmp({S.psd.bands.name}, Cl.band(i)));
    if isempty(b), V = Lk.M.(char(Cl.measure(i))); else, V = Lk.M.(char(Cl.measure(i)))(:, :, b); end
    y = mean(V(:, in), 2, 'omitnan');
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 520 430]);
    ax = axes(fig);  hold(ax, 'on');
    if Cl.kind(i) == "comparison"
        g = Gr(strcmp([Gr.name], Cl.test(i)));
        if isempty(g), close(fig); continue; end
        xt = draw_groups(ax, g, y, 18);
        set(ax, 'XTick', 1:size(g.in, 2), 'XTickLabel', xt, 'TickLabelInterpreter', 'none');
        xlim(ax, [0.4, size(g.in, 2) + 0.6]);
        eff = sprintf('mean g %.2f', Cl.mean_effect(i));
    else
        if isempty(T), close(fig); continue; end
        % the score and the cluster's mean as their correlation was tested: the
        % set's subjects, and the covariates the test used (its Covariates)
        [x, y, adj] = psd_partial_values(S, T, Lk.ids, Cl.scale(i), y, Cl.test(i), tested_covariates(res, Cl(i, :)));
        scatter(ax, x, y, 26, [0.2 0.2 0.2], 'filled', 'MarkerFaceAlpha', 0.7);
        xlabel(ax, [char(Cl.scale(i)) adj], 'Interpreter', 'none');
        eff = sprintf('mean partial r %.2f', Cl.mean_effect(i));
    end
    ylabel(ax, sprintf('%s, cluster mean', measure_label(char(Cl.measure(i)), Lk.level)), 'Interpreter', 'none');
    members = strjoin(units, ' ');
    if strlength(members) > 90, members = extractBefore(members, 88) + " ..."; end
    lines = {sprintf('%s %s, %s: cluster %d (%d %s), %s, p = %.4f, p_bb = %.4f', Lk.name, ...
        strtrim(Cl.measure(i) + " " + Cl.band(i)), Cl.test(i), Cl.cluster(i), Cl.size(i), unit_word(Lk.level), ...
        eff, Cl.cluster_p(i), Cl.cluster_p_bb(i)), members};
    if within, lines{end + 1} = 'significant within its family only (p x maps <= alpha): exploratory'; end
    title(ax, lines, 'Interpreter', 'none', 'FontSize', 8);
    box(ax, 'on');
    exportgraphics(fig, fullfile(fig_dir, sprintf('cluster_%s_%d.png', Lk.name, i)), 'Resolution', 150);
    close(fig);
end
end

function c = tested_covariates(res, cl)
% the covariates of the test behind cluster CL (one row of the cluster
% table): the Covariates of its rows in the correlation table of its family,
% set and scale; missing when not found
c = string(missing);
if isempty(res), return; end
r = res(string({res.family}) == cl.family & string({res.measure}) == cl.measure & string({res.band}) == cl.band);
for k = 1:numel(r)
    X = r(k).C;
    if isempty(X) || height(X) == 0 || ...
            ~all(ismember({'Covariates', 'CorrelationSet', 'Scale', 'cluster'}, X.Properties.VariableNames))
        continue
    end
    j = find(X.CorrelationSet == cl.test & X.Scale == cl.scale & X.cluster == cl.cluster, 1);
    if ~isempty(j), c = string(X.Covariates(j)); return; end
end
end

%% ===== small helpers =====
function xt = draw_groups(ax, g, y, sz)
% a box and the points of each group of g (the columns of g.in; their
% labels with n returned); a paired comparison: each subject's two
% recordings joined by a grey line, the points not jittered
if strcmp(g.kind, 'paired') && ~isempty(g.pairs)
    p = g.pairs(all(~isnan(y(g.pairs)), 2), :);
    if ~isempty(p)
        plot(ax, repmat([1; 2], 1, size(p, 1)), reshape(y(p), [], 2)', '-', 'Color', [0.6 0.6 0.6 0.5], ...
            'HandleVisibility', 'off');
    end
end
xt = strings(1, size(g.in, 2));
for j = 1:size(g.in, 2)
    v = y(g.in(:, j));  v = v(~isnan(v));
    xt(j) = sprintf('%s (n = %d)', g.names(j), numel(v));
    if isempty(v), continue; end
    boxchart(ax, repmat(j, numel(v), 1), v, 'BoxFaceColor', g.colours(j, :), 'WhiskerLineColor', ...
        g.colours(j, :), 'MarkerStyle', 'none', 'BoxWidth', 0.5);
    if strcmp(g.kind, 'paired')
        scatter(ax, repmat(j, numel(v), 1), v, sz, g.colours(j, :), 'filled', 'MarkerFaceAlpha', 0.7);
    else
        swarmchart(ax, repmat(j, numel(v), 1), v, sz, g.colours(j, :), 'filled', 'MarkerFaceAlpha', 0.7, ...
            'XJitterWidth', 0.35);
    end
end
end

function s = map_g_name(S, cmp)
% the effect size of the tests' maps: Hedges' g (adjusted with
% S.covariates: perm_ancova_maxT); paired: g_av (adjusted with the
% comparison's covariates: perm_paired_maxT); group x change: the g of the
% subjects' changes
s = 'Hedges'' g';
if ~isempty(S.covariates), s = 'adjusted g'; end
if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by)
    if isfield(cmp, 'change') && ~isempty(cmp.change)
        s = [s ' of the changes'];
    else
        s = 'g_av';
        if isfield(cmp, 'covariates') && ~isempty(cmp.covariates), s = 'adjusted g_av'; end
    end
end
end

function s = g_word(g)
% the effect size of the box plots' titles (psd_group_g)
switch g.kind
    case 'paired', s = 'g_av';
    case 'change', s = 'g of the changes';
    otherwise, s = 'g';
end
end

function s = measure_label(m, level)
unit = 'microvolts^2';
if strcmp(level, 'source'), unit = 'a.u.'; end
switch m
    case 'absolute', s = sprintf('log10 band power (%s)', unit);
    case 'relative', s = 'relative power (%)';
    case 'periodic', s = 'log10 power above the 1/f fit';
    case 'exponent', s = '1/f exponent';
    case 'offset', s = '1/f offset (log10)';
    case 'alpha_frequency', s = 'alpha frequency (Hz)';
    otherwise, s = m;
end
end

function w = unit_word(level, one)
w = 'channels';
if strcmp(level, 'source'), w = 'regions'; end
if nargin > 1, w = w(1:end - 1); end
end

function s = safe(x)
% a name for a file: 'patient - control' -> 'patient_control'
s = char(regexprep(strtrim(string(x)), '[^A-Za-z0-9]+', '_'));
end
