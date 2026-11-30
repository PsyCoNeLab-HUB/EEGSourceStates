function V = psd_vertex_maps(S, L, out)
%PSD_VERTEX_MAPS Band power of every source of the cortex: values and maps (descriptive, not tested).
%   V = psd_vertex_maps(S, L, out) (run_psd_analysis, S.psd.vertex_maps)
%   for every inverse method of the regions' levels of L: the PSD of each
%   source (vertex) of each recording (pow_vertex of psd_spectra: w' C(f) w,
%   w the source's inverse filter, C the channels' cross-spectra: each
%   source's power from the cross-spectral matrix, as LORETA's band images,
%   Frei et al. 2001), and from it, per source and band of S.psd.bands
%   (psd_measures, the recording's band edges): 'absolute' (log10 band
%   power) and 'relative' (% of S.psd.total), those of S.psd.measures.
%   Written to <out>/vertex_values_<inverse>.mat (struct V): the
%   recordings (stems, ids), the bands, the values (recordings x sources x
%   bands, single), per comparison of S.comparisons (kind: 'groups',
%   'paired', 'change', psd_groups) each group's mean and Hedges' g (A - B,
%   no covariates; a paired comparison: each side's mean over the pairs
%   and g_av; a group x change comparison: each group's mean change and
%   the g of the changes, psd_group_g), per scale of S.correlations (its
%   subjects, zero_as_missing; the scales as the tests choose them,
%   set_scales) the r with the source's value (S.correlation_type, no
%   covariates; per band, the recordings without the band at any source,
%   such as an anchored band without IAF, left out: n_band). Only the
%   recordings the tests use (a row in the subject table and a group of
%   S.groups, psd_groups). These describe; they are not tested (the tests
%   are on the channels and regions).
%   With S.figures, in <out>/figures:
%     vertex_<measure>_<inverse>_<comparison>.png  one row per band: each
%       group's mean (left, top and right; a group x change comparison:
%       each group's mean change, on a blue-white-red scale centred on 0),
%       then g, g_av or the g of the changes (blue: A < B, red: A > B)
%     vertex_<measure>_<inverse>.png  without comparisons: all recordings'
%       mean
%     vertex_<measure>_<inverse>_<comparison>.fig  the g maps in 3-D, a
%       brain per band, to turn with the mouse
%     vertex_<measure>_<inverse>_r_<set>_<scale>.png  r per band (up to
%       10 scales in all; more: in the .mat only)
%   Needs one cortex for every recording: the shipped head, or S.anatomy
%   without S.anatomy_individual; otherwise, or when the spectra were
%   computed without S.psd.vertex_maps, nothing is written (a message says
%   why).
%   The log gets a line before the sources' spectra are read and, as the
%   figures are drawn, a line per figure (its number, file and seconds):
%   each shows every source in every band, which can take a while on a
%   computer without a graphics card.
V = struct([]);
o = S.psd;
if ~o.vertex_maps, return; end
if S.anatomy_individual
    fprintf('Vertex maps: not made, each recording has its own cortex (S.anatomy_individual)\n');
    return
end
meas = intersect({'absolute', 'relative'}, o.measures, 'stable');
if isempty(meas), return; end
T = [];
try
    T = read_subject_table(S);
catch
end
bands = string({o.bands.name});
nb = numel(bands);
for k = find(strcmp({L.level}, 'source'))
    Lk = L(k);
    nr = numel(Lk.stems);
    vals = struct();
    nv = [];
    fprintf('Vertex maps (%s): reading the sources'' spectra of %d recordings\n', Lk.inverse, nr);
    for i = 1:nr
        c = fullfile(S.results, 'PSD', 'spectra', 'source', [Lk.stems{i} '.mat']);
        w = load(c, 'r');
        x = w.r.inverses(strcmp({w.r.inverses.inverse}, Lk.inverse));
        if ~isfield(x, 'pow_vertex') || isempty(x.pow_vertex)
            fprintf('Vertex maps (%s): not made, %s has no sources'' spectra (S.psd.vertex_maps was false)\n', ...
                Lk.inverse, Lk.stems{i});
            vals = [];
            break
        end
        if isempty(nv)
            nv = size(x.pow_vertex, 1);
            for m = meas, vals.(m{1}) = nan(nr, nv, nb, 'single'); end
        elseif size(x.pow_vertex, 1) ~= nv
            fprintf('Vertex maps (%s): not made, the recordings have different cortices\n', Lk.inverse);
            vals = [];
            break
        end
        M = psd_measures(x.freq, double(x.pow_vertex), [], o, Lk.iaf(i), S.iaf);
        for m = meas, vals.(m{1})(i, :, :) = single(M.(m{1})); end
    end
    if isempty(vals), continue; end
    geo = cortex_geometry(S, Lk);
    if size(geo.V, 1) ~= nv
        fprintf('Vertex maps (%s): not made, %d sources but %d vertices in the cortex of the maps\n', ...
            Lk.inverse, nv, size(geo.V, 1));
        continue
    end
    Vk = struct('inverse', Lk.inverse, 'stems', {Lk.stems}, 'ids', Lk.ids, 'bands', bands, ...
        'edges', Lk.M.edges, 'values', vals, 'groups', struct([]), 'correlations', struct([]));
    % the comparisons: means and g (the recordings of the tests only)
    [Gr, keep] = psd_groups(S, T, Lk);
    for c = 1:numel(Gr)
        G = struct('name', Gr(c).name, 'kind', Gr(c).kind, 'names', Gr(c).names, 'n', sum(Gr(c).in, 1), ...
            'conds', Gr(c).conds);
        if strcmp(Gr(c).kind, 'change')               % each group's mean change, and the g of the changes
            G.names = Gr(c).sides + ": change " + Gr(c).conds(1) + " - " + Gr(c).conds(2);
            G.n = [nnz(Gr(c).isA), nnz(~Gr(c).isA)];
        end
        for m = meas
            X = double(vals.(m{1}));
            % reshape, not squeeze: with one band squeeze would turn a
            % group's sources x 1 mean into 1 x sources
            if strcmp(Gr(c).kind, 'change')
                Dx = X(Gr(c).pairs(:, 1), :, :) - X(Gr(c).pairs(:, 2), :, :);
                mu = cat(3, reshape(mean(Dx(Gr(c).isA, :, :), 1, 'omitnan'), nv, nb), ...
                    reshape(mean(Dx(~Gr(c).isA, :, :), 1, 'omitnan'), nv, nb));
            else
                mu = nan(nv, nb, size(Gr(c).in, 2));
                for j = 1:size(Gr(c).in, 2)
                    mu(:, :, j) = reshape(mean(X(Gr(c).in(:, j), :, :), 1, 'omitnan'), nv, nb);
                end
            end
            G.(m{1}) = struct('mean', single(mu), 'g', []);
            if ~strcmp(Gr(c).kind, 'groups')          % paired: g_av; change: g of the changes (psd_group_g)
                G.(m{1}).g = single(reshape(psd_group_g(Gr(c), reshape(X, nr, [])), nv, nb));
            elseif size(Gr(c).in, 2) == 2
                G.(m{1}).g = single(g_columns(X(Gr(c).in(:, 1), :, :), X(Gr(c).in(:, 2), :, :)));
            end
        end
        Vk.groups = [Vk.groups, G];
    end
    % the correlations: r with each scale
    if ~isempty(T)
        [okT, row] = ismember(string(Lk.ids), string(T.(S.id_column)));
        for cs = S.correlations(:)'
            scales = set_scales(T, cs.columns, cs.covariates, S);   % as the tests (joined measures when named exactly)
            scales = scales(arrayfun(@(sc) isnumeric(T.(sc)), scales));
            insub = false(nr, 1);
            insub(okT) = select_subjects(T(row(okT), :), cs.subjects);
            insub = insub & keep;                     % the recordings of the tests only
            for sc = scales
                xs = nan(nr, 1);
                xs(okT) = double(T.(sc)(row(okT)));
                if cs.zero_as_missing, xs(xs == 0) = NaN; end
                use = insub & ~isnan(xs);
                if nnz(use) < 4, continue; end
                C = struct('set', string(cs.name), 'scale', sc, 'type', string(S.correlation_type), 'n', nnz(use), ...
                    'n_band', zeros(1, nb));
                x = xs(use);
                for m = meas
                    X = double(vals.(m{1})(use, :, :));
                    r = nan(nv, nb);
                    for b = 1:nb
                        Y = X(:, :, b);
                        rec = ~all(isnan(Y), 2);     % without the band at any source (an anchored band without IAF): left out
                        C.n_band(b) = nnz(rec);
                        if nnz(rec) < 4, continue; end
                        okc = all(~isnan(Y(rec, :)), 1);
                        r(okc, b) = corr(x(rec), Y(rec, okc), 'Type', type_name(S.correlation_type));
                    end
                    C.(m{1}) = single(r);
                end
                Vk.correlations = [Vk.correlations, C];
            end
        end
    end
    V = [V, Vk]; %#ok<AGROW>
    file = fullfile(out, sprintf('vertex_values_%s.mat', Lk.inverse));
    save(file, 'Vk', '-v7.3');
    fprintf('Vertex maps (%s): %d recordings x %d sources x %d bands (%s), %d comparison(s), %d correlation(s): %s\n', ...
        Lk.inverse, nr, nv, nb, strjoin(meas, ', '), numel(Vk.groups), numel(Vk.correlations), file);
    if S.figures
        try
            figures(Vk, geo, meas, fullfile(out, 'figures'));
        catch err
            fprintf(2, 'Vertex map figures (%s) failed: %s\n', Lk.inverse, err.message);
        end
    end
end
end

function g = g_columns(A, B)
% Hedges' g of every column (sources x bands) of A against B (recordings
% first), as hedges_g: the pooled SD (df = na + nb - 2), Hedges' exact J
na = sum(~isnan(A), 1);  nb = sum(~isnan(B), 1);
df = na + nb - 2;
sp = sqrt(((na - 1) .* var(A, 0, 1, 'omitnan') + (nb - 1) .* var(B, 0, 1, 'omitnan')) ./ df);
% Hedges' J only where it is defined (df >= 2): gammaln stops on the
% negative argument of a source or band with fewer than 2 values in all
J = nan(size(df));
k = df >= 2;
J(k) = exp(gammaln(df(k) / 2) - log(sqrt(df(k) / 2)) - gammaln((df(k) - 1) / 2));
g = J .* (mean(A, 1, 'omitnan') - mean(B, 1, 'omitnan')) ./ sp;
g(na < 2 | nb < 2 | ~(sp > 0)) = NaN;
g = reshape(g, size(A, 2), size(A, 3));
end

function t = type_name(x)
t = 'Pearson';
if strcmpi(x, 'spearman'), t = 'Spearman'; end
end

function figures(Vk, geo, meas, fig_dir)
if ~isfolder(fig_dir), mkdir(fig_dir); end
views = {'left lateral', 'dorsal', 'right lateral'};
names = {'left', 'top (L | R)', 'right'};
seq = parula(256);
div = diverging_map();
bands = Vk.bands;
n_r = numel(Vk.correlations);
n_fig = numel(meas) * (sum(arrayfun(@(G) 1 + ~isempty(G.(meas{1}).g), Vk.groups)) + (n_r <= 10) * n_r);
fprintf('Vertex maps (%s): drawing %d figure(s), every source in %d band(s) (a line per figure)\n', ...
    Vk.inverse, n_fig, numel(bands));
n_done = 0;
for m = meas
    for G = Vk.groups                                 % (no comparisons: one group, all recordings)
        mu = double(G.(m{1}).mean);
        P = arrayfun(@(j) mu(:, :, j), 1:size(mu, 3), 'UniformOutput', false);
        heads = cellstr(compose('%s (n = %d)', G.names(:), G.n(:)))';
        g = double(G.(m{1}).g);
        gname = g_name(G);                            % Hedges' g, g_av or the g of the changes
        change = strcmp(G.kind, 'change');            % the means are mean changes
        plabel = unit_label(m{1});
        stem = sprintf('vertex_%s_%s', m{1}, Vk.inverse);
        what = 'mean';
        if change
            plabel = sprintf('change in %s (%s - %s)', plabel, G.conds(1), G.conds(2));
            what = sprintf('each group''s mean change (%s - %s) and the %s (%s)', G.conds(1), G.conds(2), ...
                gname, G.name);
        elseif ~isempty(g)
            what = sprintf('group means and %s (%s)', gname, G.name);
        end
        if ~isempty(g), stem = [stem '_' safe(G.name)]; end
        tf = tic;
        draw(geo, P, heads, g, bands, views, names, seq, div, plabel, gname, ...
            sprintf('%s, %s power of every source: %s; descriptive, not tested', Vk.inverse, m{1}, what), ...
            fullfile(fig_dir, [stem '.png']), change);
        n_done = drawn(n_done, n_fig, [stem '.png'], tf);
        if ~isempty(g)
            tf = tic;
            brains_3d(geo, g, bands, div, sprintf('%s, %s power: %s (%s; descriptive)', ...
                Vk.inverse, m{1}, gname, G.name), gname, fullfile(fig_dir, [stem '.fig']));
            n_done = drawn(n_done, n_fig, [stem '.fig'], tf);
        end
    end
    if n_r > 10
        if strcmp(m{1}, meas{1})
            fprintf('Vertex maps (%s): %d correlations, their maps not drawn (more than 10; in the .mat)\n', Vk.inverse, n_r);
        end
        continue
    end
    for C = Vk.correlations
        rname = 'r';
        if strcmpi(C.type, 'spearman'), rname = 'Spearman r'; end
        file = sprintf('vertex_%s_%s_r_%s_%s.png', m{1}, Vk.inverse, safe(C.set), safe(C.scale));
        tf = tic;
        draw(geo, {}, {}, double(C.(m{1})), bands, views, names, seq, div, '', rname, ...
            sprintf('%s, %s power of every source: %s with %s (%s, n = %d; no covariates; descriptive, not tested)', ...
            Vk.inverse, m{1}, rname, C.scale, C.set, C.n), fullfile(fig_dir, file), false);
        n_done = drawn(n_done, n_fig, file, tf);
    end
end
end

function n = drawn(n, n_fig, file, t)
% a line of the log per figure: its number, file and the seconds it took
n = n + 1;
fprintf('  [%d/%d] %s (%.0f s)\n', n, n_fig, file, toc(t));
end

function draw(geo, P, heads, E, bands, views, names, seq, div, plabel, elabel, ttl, file, centred)
% one row per band, a panel (three views and its colour bar) per map: the
% maps of P (sources x bands each, one scale per band, shared by them:
% sequential on the 2nd to 98th percentiles; centred, for changes: blue -
% white - red, symmetric about 0 on the 98th percentile of |value|) and of
% E (sources x bands, one diverging scale for all bands)
nv = numel(views);  nb = numel(bands);
np = numel(P);  ne = ~isempty(E);
npan = np + ne;
width = npan * (nv * 185 + 70) + 60;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 width, 175 * nb + 120]);
tl = tiledlayout(fig, nb, npan, 'TileSpacing', 'compact', 'Padding', 'compact');
if ne
    e = prctile(abs(E(:)), 99);
    if ~(e > 0), e = 1; end
end
pmap = seq;
if centred, pmap = div; end
for b = 1:nb
    if np
        v = cell2mat(cellfun(@(x) x(:, b), P, 'UniformOutput', false));
        if centred
            lim = prctile(abs(v(:)), 98) * [-1 1];
            if ~(lim(2) > 0), lim = [-1 1]; end
        else
            lim = prctile(v(:), [2 98]);
            if ~(lim(2) > lim(1)), lim = lim(1) + [-1 1]; end
        end
    end
    for j = 1:npan
        t = tiledlayout(tl, 1, nv, 'TileSpacing', 'none', 'Padding', 'tight');
        t.Layout.Tile = (b - 1) * npan + j;
        for w = 1:nv
            ax = nexttile(t);
            if j <= np
                cortex_view(ax, geo, struct('vertex', P{j}(:, b)), lim, pmap, views{w});
            else
                cortex_view(ax, geo, struct('vertex', E(:, b)), [-e e], div, views{w});
            end
            if b == 1, title(ax, names{w}, 'FontSize', 8, 'FontWeight', 'normal'); end
        end
        cb = colorbar(ax);
        cb.Layout.Tile = 'east';
        cb.FontSize = 7;
        if j <= np, cb.Label.String = plabel; else, cb.Label.String = elabel; end
        cb.Label.Interpreter = 'none';                % g_av as written
        if b == 1
            h = elabel;
            if j <= np, h = heads{j}; end
            title(t, h, 'FontSize', 9, 'FontWeight', 'bold', 'Interpreter', 'none');
        end
        if j == 1, ylabel(t, bands(b), 'FontSize', 9, 'FontWeight', 'bold', 'Interpreter', 'none'); end
    end
end
title(tl, wrap_text(ttl, floor(width / 6.5)), 'FontSize', 10, 'Interpreter', 'none');
exportgraphics(fig, file, 'Resolution', 150);
close(fig);
end

function brains_3d(geo, E, bands, cmap, ttl, elabel, file)
% E in 3-D, one brain per band, saved as a MATLAB figure that opens visible
% and can be turned with the mouse (as psd_figures' cortex maps)
nb = numel(bands);
nc = min(nb, 4);  nr = ceil(nb / nc);
e = prctile(abs(E(:)), 99);
if ~(e > 0), e = 1; end
width = 330 * nc + 90;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 width, 300 * nr + 70], ...
    'Name', ttl, 'NumberTitle', 'off');
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
for b = 1:nb
    ax = nexttile(tl);
    cortex_view(ax, geo, struct('vertex', E(:, b)), [-e e], cmap, '3d');
    title(ax, bands(b), 'Interpreter', 'none', 'FontSize', 10);
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = elabel;
cb.Label.Interpreter = 'none';
title(tl, [wrap_text(ttl, floor(width / 6.5)), {'Turn a brain with the mouse'}], 'FontSize', 10, ...
    'Interpreter', 'none');
set(fig, 'CreateFcn', ['set(gcbo, ''Visible'', ''on''); r = rotate3d(gcbo); ' ...
    'r.ActionPostCallback = @(~, e) camlight(findobj(e.Axes, ''Type'', ''light''), ''headlight''); ' ...
    'r.Enable = ''on''; clear r']);
savefig(fig, file);
close(fig);
end

function s = unit_label(m)
s = 'log10 power';
if strcmp(m, 'relative'), s = '% of total power'; end
end

function s = g_name(G)
% the effect size of a comparison's maps, as psd_group_g computes it (no
% covariates): Hedges' g; g_av (paired); the g of the changes (group x change)
switch G.kind
    case 'paired', s = 'g_av';
    case 'change', s = 'Hedges'' g of the changes';
    otherwise, s = 'Hedges'' g';
end
end

function c = wrap_text(s, n)
% s in lines of at most about n characters, split at spaces (as psd_figures)
words = split(string(s), " ")';
c = {};
line = "";
for w = words(strlength(words) > 0)
    if line == "", t = w; else, t = line + " " + w; end
    if strlength(t) > n && line ~= ""
        c{end + 1} = char(line); %#ok<AGROW>
        line = w;
    else
        line = t;
    end
end
if line ~= "", c{end + 1} = char(line); end
end

function cmap = diverging_map()
% blue - white - red (ColorBrewer RdBu, 11 classes, interpolated), as psd_figures
k = [5 48 97; 33 102 172; 67 147 195; 146 197 222; 209 229 240; 247 247 247; 253 219 199; 244 165 130; ...
    214 96 77; 178 24 43; 103 0 31] / 255;
cmap = interp1(linspace(0, 1, size(k, 1)), k, linspace(0, 1, 256));
end

function s = safe(x)
% a name for a file: 'patient - control' -> 'patient_control' (as psd_figures)
s = char(regexprep(strtrim(string(x)), '[^A-Za-z0-9]+', '_'));
end
