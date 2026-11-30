function psd_figures(S, L, stats, fig_dir)
%PSD_FIGURES Figures of the PSD analysis: group spectra, box plots, scalp and cortex maps, clusters.
%   psd_figures(S, L, stats, fig_dir) (run_psd_analysis, with S.figures).
%   The groups are those of each comparison of S.comparisons ("A - B":
%   names A and B, psd_groups), each name in the same colour in every
%   figure; without comparisons, all recordings together. Only the
%   recordings the tests use are drawn (a row in the subject table and a
%   group of S.groups, as psd_statistics). Per level (sensor,
%   source_<inverse>):
%   spectra_<level>_<comparison>.png   each group's mean spectrum with its
%       95% CI (t over recordings): log10 PSD averaged over the channels or
%       regions, and the same above the 1/f fit (log10 PSD minus the
%       specparam aperiodic fit), the edges of S.psd.bands marked (a group
%       x change comparison: each group in each condition)
%   boxplots_<level>_<measure>_<comparison>.png   the measure averaged over
%       the channels or regions, per band (or exponent, offset, alpha
%       frequency): box, each recording, n; Hedges' g in the title is
%       descriptive (the tests are per channel or region, in the maps).
%       A paired comparison: each subject's two recordings joined by a
%       line, g_av in the title; a group x change comparison: what was
%       tested, each subject's change (change{1} - change{2}), one box per
%       group, the g of the changes in the title (psd_group_g)
%   map_<level>_<measure>_<comparison>.png   the g of each channel's test
%       (Hedges' g; g_av for a paired comparison; the g of the changes for
%       a group x change comparison; "adjusted" when the test used
%       covariates, named in the title, read from its StatisticalTest: a
%       band whose test used others, e.g. a measure's own covariate left
%       out, says so in its panel's title)
%       (<measure> aperiodic_alpha: exponent, offset and alpha frequency)
%       (scalp map, FieldTrip's ft_plot_topo, interpolated inside the head)
%       or region (cortex: lateral and medial views of each hemisphere,
%       and the whole cortex from above and from below, L and R marked),
%       a row or panel per band, one colour scale per figure (blue: A < B,
%       red: A > B). Filled black dots: significant channel or region (p_bb <=
%       S.alpha); open circles: in a significant cluster (cluster_p_bb <=
%       S.alpha, psd_statistics). On the cortex the regions neither significant nor in a
%       significant cluster are paler (the note under the title says so)
%   map_source_<inverse>_..._<comparison>.fig   the same cortex maps in 3-D,
%       one brain per band, to turn with the mouse in MATLAB (openfig, or
%       a double click on the file)
%   map_<level>_<measure>_<set>_<scale>.png   the same with r (partial r
%       when the test used covariates, named; Spearman r with
%       S.correlation_type 'spearman'), for the correlations with a
%       significant channel, region or cluster
%   cluster_<level>_<n>.png   each significant cluster (clusters.csv, row
%       n): the mean of its channels or regions per group (comparisons; a
%       group x change comparison: each subject's change, per group), or
%       against the score (correlations: both adjusted for the covariates
%       the test used, plus their means, psd_partial_values), with its
%       effect, the p that decides it and its members named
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
has_tests = ~isempty(stats.res);
for k = 1:numel(L)
    Gr = psd_groups(S, T, L(k));                  % the recordings of the tests only
    geo = cortex_geometry(S, L(k));
    for c = 1:numel(Gr)
        spectra_figure(L(k), Gr(c), o, fig_dir);
        for m = intersect({'absolute', 'relative', 'periodic'}, o.measures, 'stable')
            box_figure(L(k), Gr(c), m{1}, o, fig_dir, has_tests);
        end
        if any(ismember({'aperiodic', 'alpha_frequency'}, o.measures))
            box_figure(L(k), Gr(c), 'other', o, fig_dir, has_tests);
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
            % the g as tested: its kind (g, g_av, g of the changes), adjusted
            % only when the test used covariates (named)
            [P, gname, note] = effect_name(P, g_names(cmp), map_g_name(S, cmp));
            ttl = sprintf('%s, %s: %s (%s%s)', L(k).name, map_title(m{1}, o), gname, cmp.name, note);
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
        rn = r_names(S);
        for t = unique([tests; tests_w], 'rows')'
            P = panels(sel, 'C', @(X) X.CorrelationSet == t(1) & X.Scale == t(2), 'r', S.alpha);
            % r or Spearman r, partial only when the test used covariates (named)
            [P, rname, note] = effect_name(P, rn, rn(1) + " (partial with covariates)");
            ttl = sprintf('%s, %s: %s with %s (%s%s)', L(k).name, map_title(m{1}, o), rname, t(2), t(1), note);
            file = sprintf('map_%s_%s_%s_%s.png', L(k).name, map_file(m{1}), safe(t(1)), safe(t(2)));
            if any(all(tests == t', 2))
                map_figure(L(k), geo, P, cmap, ttl, rname, fullfile(fig_dir, file));
            end
            if within && beyond(P)
                map_figure(L(k), geo, within_panels(P), cmap, ttl, rname, fullfile(wf_dir, file), true);
            end
        end
        [nf, tp] = progress(sprintf('%s: maps of %s', L(k).name, map_title(m{1}, o)), dirs, nf, tp);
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
unit = [power_unit() '/Hz'];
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
    xlabel(ax, 'Frequency (Hz)');  ylabel(ax, ylab{p}, 'Interpreter', 'none');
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

function box_figure(Lk, g, m, o, fig_dir, has_tests)
% has_tests: the maps hold the tests (the title says so)
if strcmp(m, 'other')
    names = {};
    if ismember('aperiodic', o.measures), names = {'exponent', 'offset'}; end
    if ismember('alpha_frequency', o.measures), names{end + 1} = 'alpha_frequency'; end
    Y = cellfun(@(x) mean(Lk.M.(x), 2, 'omitnan'), names, 'UniformOutput', false);
    ylab = cellfun(@(x) measure_label(x, Lk.level), names, 'UniformOutput', false);   % with their units
    file = sprintf('boxplots_%s_aperiodic_alpha_%s.png', Lk.name, safe(g.name));
else
    names = {o.bands.name};
    Y = arrayfun(@(b) mean(Lk.M.(m)(:, :, b), 2, 'omitnan'), 1:numel(names), 'UniformOutput', false);
    ylab = repmat({measure_label(m, Lk.level)}, 1, numel(names));
    file = sprintf('boxplots_%s_%s_%s.png', Lk.name, m, safe(g.name));
end
np = numel(names);
nc = min(np, 4);  nr = ceil(np / nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 300 * nc, 300 * nr + 20]);
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
with_g = size(g.in, 2) == 2 || ~strcmp(g.kind, 'groups');   % no g for all recordings together
for p = 1:np
    ax = nexttile(tl);  hold(ax, 'on');
    y = Y{p};
    xt = draw_groups(ax, g, y, 14);
    set(ax, 'XTick', 1:numel(xt), 'XTickLabel', xt, 'TickLabelInterpreter', 'none', 'FontSize', 8);
    xlim(ax, [0.4, numel(xt) + 0.6]);
    ylabel(ax, value_label(g, ylab{p}), 'Interpreter', 'none');
    t = {strrep(names{p}, '_', ' ')};
    if with_g                                         % A - B, as the tests; two lines when long
        e = sprintf('%s = %.2f', g_word(g), psd_group_g(g, y));
        if numel(t{1}) + numel(e) > 36, t{2} = e; else, t{1} = [t{1} ': ' e]; end
    end
    title(ax, t, 'Interpreter', 'none', 'FontSize', 9);
    box(ax, 'on');
end
head = sprintf('%s, mean of the %s (%s)', Lk.name, unit_word(Lk.level), g.name);
what = '';
if strcmp(g.kind, 'change')
    what = sprintf('each subject''s change (%s - %s), as tested; ', g.conds(1), g.conds(2));
end
if with_g
    what = [what 'g descriptive'];
    if has_tests, what = [what sprintf(', tests per %s in the maps', unit_word(Lk.level, 1))]; end
end
n = floor(300 * nc / 6.5);                            % characters per line at this width
title(tl, [wrap_text(head, n), wrap_text(what, n)], 'Interpreter', 'none', 'FontSize', 10);
exportgraphics(fig, fullfile(fig_dir, file), 'Resolution', 150);
close(fig);
end

%% ===== maps =====
function ms = map_measures(o)
ms = intersect({'absolute', 'relative', 'periodic'}, o.measures, 'stable');
if any(ismember({'aperiodic', 'alpha_frequency'}, o.measures)), ms{end + 1} = 'other'; end
end

function s = map_title(m, o)
% the measure in a map's title; 'other': the measures of S.psd.measures it holds
s = m;
if ~strcmp(m, 'other'), return; end
parts = {};
if ismember('aperiodic', o.measures), parts = {'exponent', 'offset'}; end
if ismember('alpha_frequency', o.measures), parts{end + 1} = 'alpha frequency'; end
s = strjoin(parts, ', ');
end

function s = map_file(m)
s = m;
if strcmp(m, 'other'), s = 'aperiodic_alpha'; end
end

function P = panels(sel, kind, pick, col, alpha)
% one panel per family of sel: values (col: g or r), significant units,
% members of significant clusters, and the same significant within their
% family (within_flags: wsig, wclu); cov: the covariates its test used
% ("" for none; missing when the table does not say)
P = struct('title', {}, 'val', {}, 'sig', {}, 'clu', {}, 'wsig', {}, 'wclu', {}, 'cov', {});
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
    P(end + 1) = struct('title', strrep(t, '_', ' '), 'val', v, 'sig', s, 'clu', c, 'wsig', ws, 'wclu', wc, ...
        'cov', test_covariates(X, kind)); %#ok<AGROW>
end
end

function c = test_covariates(X, kind)
% the covariates of the test of these rows (one family and test): a
% comparison's from its StatisticalTest, a correlation's from its
% Covariates column ("none": ""); missing when the table has neither
c = string(missing);
if kind == "G" && ismember('StatisticalTest', X.Properties.VariableNames)
    c = used_covariates(X.StatisticalTest(1));
elseif kind == "C" && ismember('Covariates', X.Properties.VariableNames)
    c = strtrim(string(X.Covariates(1)));
    if ismissing(c) || c == "none", c = ""; end
end
end

function c = used_covariates(test)
% the covariates in a comparison's StatisticalTest: "ANCOVA (age, sex=m),
% Welch-type G, ..." or "paired t, covariates (dose (change)), ..." (the
% brackets matched, as a paired covariate's name holds some); "" for none
c = "";
test = char(string(test));
k = regexp(test, '(ANCOVA|covariates) \(', 'end', 'once');
if isempty(k), return; end
depth = 1;  j = k;
while depth > 0 && j < numel(test)
    j = j + 1;
    depth = depth + (test(j) == '(') - (test(j) == ')');
end
c = string(strtrim(test(k + 1:j - 1)));
end

function [P, name, note] = effect_name(P, names, fallback)
% the effect's name from the covariates the panels' tests used (P.cov):
% names(1) (e.g. "Hedges' g") when most panels used none, names(2)
% ("adjusted g") otherwise, these covariates in the note ('; adjusted for
% ...'); a panel whose test used others (e.g. a measure's own covariate
% left out, own_covariates) says so in its title. fallback: the name when
% the tables do not say which covariates were used
name = char(fallback);  note = '';
c = string({P.cov});
if isempty(c) || any(ismissing(c)), return; end
[u, ~, j] = unique(c);
common = u(mode(j));
name = char(names(1 + (common ~= "")));
if common ~= "", note = char("; adjusted for " + common); end
for p = find(c ~= common)
    if c(p) == "", s = " (not adjusted)"; else, s = " (adjusted for " + c(p) + ")"; end
    P(p).title = char(P(p).title + s);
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
    nm = cluster_maps(Cl(i, :), res);
    if isnan(nm), continue; end
    w(i) = min(1, Cl.cluster_p(i) * nm) <= alpha;
end
end

function nm = cluster_maps(cl, res)
% the maps of the family of cluster CL (one row of clusters.csv): 1 for a
% comparison, the scales of its correlation set (as psd_statistics counts
% them); NaN when its correlation table is not found
nm = 1;
if cl.kind ~= "correlation", return; end
r = res(strcmp({res.family}, cl.family));
if isempty(r) || isempty(r(1).C), nm = NaN; return; end
X = r(1).C;
nm = numel(unique(X.Scale(X.CorrelationSet == cl.test)));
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
    width = 280 * nc + 80;
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 width, 290 * nr + 70]);
    tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    for p = 1:np
        ax = nexttile(tl);
        topo(ax, geo, P(p), clim, cmap);
        title(ax, wrap_text(P(p).title, 45), 'Interpreter', 'none', 'FontSize', 9);
    end
else
    views = {'left lateral', 'left medial', 'right medial', 'right lateral', 'dorsal', 'ventral'};
    names = [views(1:4), {'dorsal (L | R)', 'ventral (R | L)'}];   % from below the left is on the right
    nv = numel(views);
    width = nv * 215 + 80;
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 width, 190 * np + 70]);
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
cb.Label.Interpreter = 'none';                        % g_av as written, not g with a subscript
title(tl, map_heading(ttl, mark_note(within, geo.level), width), 'FontSize', 10, 'Interpreter', 'tex');
exportgraphics(fig, file, 'Resolution', 150);
close(fig);
if ~strcmp(geo.level, 'sensor'), cortex_3d(geo, P, cmap, clim, ttl, clabel, strrep(file, '.png', '.fig'), within); end
end

function lines = map_heading(ttl, note, width)
% a map's title (TeX: its special characters escaped) and the note on its
% marks, in lines that fit the figure's width (about 6.5 pixels per
% character at font size 10); the note's parts are never split
n = max(40, floor(width / 6.5));
lines = cellfun(@tex_text, wrap_text(ttl, n), 'UniformOutput', false);
lines = [lines, wrap_pieces(note, n, '; ')];
end

function s = mark_note(within, level)
% the parts of the note under a map's title that say what its marks are (TeX);
% on the cortex the regions not marked are paler (cortex_view)
if within
    s = {'significant within its family only, exploratory: filled dot p_{maxT family} \leq \alpha', ...
        'open circle: cluster p \times maps \leq \alpha'};
else
    s = {'filled dot: significant (p_{bb} \leq \alpha)', 'open circle: in a significant cluster'};
end
if ~strcmp(level, 'sensor'), s{end + 1} = 'paler: neither'; end
end

function s = tex_text(s)
% text shown as written under the TeX interpreter
s = regexprep(char(s), '([\\_^{}])', '\\$1');
end

function cortex_3d(geo, P, cmap, clim, ttl, clabel, file, within)
% the cortex maps in 3-D, one brain per band, saved as a MATLAB figure that
% opens visible and can be turned with the mouse
np = numel(P);
nc = min(np, 4);  nr = ceil(np / nc);
width = 330 * nc + 90;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 width, 300 * nr + 90], ...
    'Name', ttl, 'NumberTitle', 'off');
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:np
    ax = nexttile(tl);
    cortex_view(ax, geo, P(p), clim, cmap, '3d');
    title(ax, wrap_text(P(p).title, 50), 'Interpreter', 'none', 'FontSize', 10);
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = clabel;
cb.Label.Interpreter = 'none';
title(tl, [map_heading(ttl, mark_note(within, geo.level), width), {'Turn a brain with the mouse'}], ...
    'FontSize', 10, 'Interpreter', 'tex');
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
width = 560;
n = floor(width / 6.6);                               % characters per title line (bold, font size 8)
for i = rows(:)'
    units = split(Cl.units(i), "; ");          % names may hold spaces (regions)
    in = ismember(lower(string(Lk.units)), lower(units));
    b = find(strcmp({S.psd.bands.name}, Cl.band(i)));
    if isempty(b), V = Lk.M.(char(Cl.measure(i))); else, V = Lk.M.(char(Cl.measure(i)))(:, :, b); end
    y = mean(V(:, in), 2, 'omitnan');
    lab = sprintf('%s, cluster mean', measure_label(char(Cl.measure(i)), Lk.level));
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 width 520]);
    tl = tiledlayout(fig, 1, 1, 'Padding', 'compact');   % room for the title's lines above the axes
    ax = nexttile(tl);  hold(ax, 'on');
    if Cl.kind(i) == "comparison"
        g = Gr(strcmp([Gr.name], Cl.test(i)));
        if isempty(g), close(fig); continue; end
        xt = draw_groups(ax, g, y, 18);           % a group x change comparison: the changes, as tested
        set(ax, 'XTick', 1:numel(xt), 'XTickLabel', xt, 'TickLabelInterpreter', 'none');
        xlim(ax, [0.4, numel(xt) + 0.6]);
        ylabel(ax, value_label(g, lab), 'Interpreter', 'none');
        test = char(Cl.test(i));
    else
        if isempty(T), close(fig); continue; end
        % the score and the cluster's mean as their correlation was tested: the
        % set's subjects, and the covariates the test used (its Covariates),
        % each adjusted plus its mean (both axes in their units)
        [x, y, adj] = psd_partial_values(S, T, Lk.ids, Cl.scale(i), y, Cl.test(i), tested_covariates(res, Cl(i, :)));
        scatter(ax, x, y, 26, [0.2 0.2 0.2], 'filled', 'MarkerFaceAlpha', 0.7);
        xlabel(ax, axis_lines(char(Cl.scale(i)), adj), 'Interpreter', 'none');
        ylabel(ax, axis_lines(lab, adj), 'Interpreter', 'none');
        test = sprintf('%s with %s', Cl.scale(i), Cl.test(i));
    end
    title(tl, cluster_title(S, Lk, Cl(i, :), res, test, units, within, n), 'Interpreter', 'none', 'FontSize', 8, ...
        'FontWeight', 'bold');
    box(ax, 'on');
    exportgraphics(fig, fullfile(fig_dir, sprintf('cluster_%s_%d.png', Lk.name, i)), 'Resolution', 150);
    close(fig);
end
end

function lines = cluster_title(S, Lk, cl, res, test, units, within, n)
% a cluster figure's title in lines of at most about n characters: what was
% tested; the cluster, its size and mean effect (named as tested: g, g_av,
% g of the changes, adjusted or not; r, partial r, Spearman r); the p that
% decides it (cluster_p_bb; within its family only: cluster_p times the
% maps of its family); its members (two lines at most)
what = strtrim(cl.measure + " " + cl.band);
lines = wrap_text(sprintf('%s, %s: %s', Lk.name, what, test), n);
lines = [lines, wrap_text(sprintf('cluster %d: %d %s, mean %s = %.2f', cl.cluster, cl.size, ...
    unit_word(Lk.level), cluster_effect(S, res, cl), cl.mean_effect), n)];
if within
    nm = cluster_maps(cl, res);
    if isnan(nm), nm = 1; end
    s = sprintf('cluster p x %d map%s = %.4g <= %g: significant within its family only, exploratory', nm, ...
        repmat('s', 1, nm > 1), min(1, cl.cluster_p * nm), S.alpha);
    if isnan(cl.cluster_p_bb)
        s = [s ' (family not selected: no p_bb)'];
    else
        s = [s sprintf(' (p_bb = %.4g)', cl.cluster_p_bb)];
    end
else
    s = sprintf('cluster p_bb = %.4g <= %g (cluster p = %.4g)', cl.cluster_p_bb, S.alpha, cl.cluster_p);
end
lines = [lines, wrap_text(s, n)];
members = wrap_text(strjoin(units, ', '), n);
if numel(members) > 2
    members = members(1:2);
    members{2} = sprintf('%s ... (%d in all)', members{2}, numel(units));
end
lines = [lines, members];
end

function s = cluster_effect(S, res, cl)
% the name of a cluster's mean effect, from the covariates its test used:
% a comparison's from the StatisticalTest of its rows, a correlation's
% from their Covariates (tested_covariates); from the settings when the
% tables do not say
if cl.kind == "correlation"
    names = r_names(S);
    c = tested_covariates(res, cl);
    if ismissing(c), s = char(names(1) + " (partial with covariates)"); return; end
    s = char(names(1 + (c ~= "none" && c ~= "")));
    return
end
cmp = S.comparisons([]);
if ~isempty(S.comparisons), cmp = S.comparisons(strcmp({S.comparisons.name}, char(cl.test))); end
if isempty(cmp)
    names = ["Hedges' g", "adjusted g"];  fallback = 'g';
else
    names = g_names(cmp(1));  fallback = map_g_name(S, cmp(1));
end
s = fallback;
r = res(string({res.family}) == cl.family);
for k = 1:numel(r)
    X = r(k).G;
    if isempty(X) || height(X) == 0 || ~all(ismember({'Comparison', 'StatisticalTest'}, X.Properties.VariableNames))
        continue
    end
    j = find(X.Comparison == cl.test, 1);
    if ~isempty(j), s = char(names(1 + (used_covariates(X.StatisticalTest(j)) ~= ""))); return; end
end
end

function c = axis_lines(label, adj)
% an axis label and, on a second line, how its values were adjusted
c = {label};
if ~isempty(adj), c{2} = strtrim(adj); end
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
% recordings joined by a grey line, the points not jittered; a group x
% change comparison: what was tested, each subject's change (change{1} -
% change{2}, g.pairs), one box per group (A, B), a dotted line at 0
y = double(y(:));
if strcmp(g.kind, 'change')
    d = y(g.pairs(:, 1)) - y(g.pairs(:, 2));
    xt = boxes(ax, {d(g.isA), d(~g.isA)}, g.sides, g.colours([1 3], :), sz, true);
    yline(ax, 0, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    return
end
if strcmp(g.kind, 'paired') && ~isempty(g.pairs)
    p = g.pairs(all(~isnan(y(g.pairs)), 2), :);
    if ~isempty(p)
        plot(ax, repmat([1; 2], 1, size(p, 1)), reshape(y(p), [], 2)', '-', 'Color', [0.6 0.6 0.6 0.5], ...
            'HandleVisibility', 'off');
    end
end
v = arrayfun(@(j) y(g.in(:, j)), 1:size(g.in, 2), 'UniformOutput', false);
xt = boxes(ax, v, g.names, g.colours, sz, ~strcmp(g.kind, 'paired'));
end

function xt = boxes(ax, v, names, colours, sz, jitter)
% a box and the points of each sample of v (a cell; NaN left out) at 1, 2,
% ...; the points jittered or (jitter false: joined by the paired lines)
% not; the labels, each name with its n, returned
xt = strings(1, numel(v));
for j = 1:numel(v)
    x = v{j}(~isnan(v{j}));
    xt(j) = sprintf('%s (n = %d)', names(j), numel(x));
    if isempty(x), continue; end
    boxchart(ax, repmat(j, numel(x), 1), x, 'BoxFaceColor', colours(j, :), 'WhiskerLineColor', ...
        colours(j, :), 'MarkerStyle', 'none', 'BoxWidth', 0.5);
    if jitter
        swarmchart(ax, repmat(j, numel(x), 1), x, sz, colours(j, :), 'filled', 'MarkerFaceAlpha', 0.7, ...
            'XJitterWidth', 0.35);
    else
        scatter(ax, repmat(j, numel(x), 1), x, sz, colours(j, :), 'filled', 'MarkerFaceAlpha', 0.7);
    end
end
end

function s = value_label(g, label)
% the axis label of a box plot: a group x change comparison shows each
% subject's change ("change in ... (T1 - T0)")
s = label;
if strcmp(g.kind, 'change'), s = sprintf('change in %s (%s - %s)', label, g.conds(1), g.conds(2)); end
end

function names = g_names(cmp)
% the effect size of a comparison's tests, [without covariates, with
% covariates]: Hedges' g (perm_ancova_maxT); paired: g_av
% (perm_paired_maxT); group x change: the g of the subjects' changes
names = ["Hedges' g", "adjusted g"];
if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by)
    if isfield(cmp, 'change') && ~isempty(cmp.change)
        names = ["Hedges' g of the changes", "adjusted g of the changes"];
    else
        names = ["g_av", "adjusted g_av"];
    end
end
end

function s = map_g_name(S, cmp)
% the effect size of the tests' maps from the settings alone (when the
% tables do not say which covariates were used): adjusted with
% S.covariates (group comparisons, group x change) or the comparison's
% covariates (paired)
names = g_names(cmp);
if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by) && ~(isfield(cmp, 'change') && ~isempty(cmp.change))
    adjusted = isfield(cmp, 'covariates') && ~isempty(cmp.covariates);
else
    adjusted = ~isempty(S.covariates);
end
s = char(names(1 + adjusted));
end

function names = r_names(S)
% the correlation of the tests, [without covariates, with covariates]
names = ["r", "partial r"];
if strcmpi(S.correlation_type, 'spearman'), names = ["Spearman r", "partial Spearman r"]; end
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
% a measure's name and unit, for labels drawn with the 'none' interpreter
unit = power_unit();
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

function u = power_unit()
% microvolts squared as written (the 'none' interpreter shows ^2 literally)
u = [char(181) 'V' char(178)];
end

function c = wrap_text(s, n)
% s in lines of at most about n characters, split at spaces (a cell; none
% for empty text)
c = wrap_pieces(split(string(s), " ")', n, ' ');
end

function c = wrap_pieces(pieces, n, sep)
% pieces (text) joined by sep into lines of at most about n characters, a
% piece never split (a longer piece is a line of its own); empty pieces
% left out
pieces = string(pieces);
pieces = pieces(strlength(pieces) > 0);
c = {};
line = "";
for p = pieces(:)'
    if line == "", t = p; else, t = line + sep + p; end
    if strlength(t) > n && line ~= ""
        c{end + 1} = char(strtrim(line + strtrim(string(sep)))); %#ok<AGROW>
        line = p;
    else
        line = t;
    end
end
if line ~= "", c{end + 1} = char(line); end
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
