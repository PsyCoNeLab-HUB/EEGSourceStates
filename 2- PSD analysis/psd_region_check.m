function C = psd_region_check(S, L, out)
%PSD_REGION_CHECK The regions' power from their signal against the mean of their sources' power (region_power_check.csv).
%   C = psd_region_check(S, L, out) (run_psd_analysis) for every level of
%   the regions (source_<inverse>, or source_<inverse>_vertexmean with
%   S.psd.region_spectra = 'vertex_mean'), from both spectra of each
%   region (psd_spectra): 'signal', the PSD of the region's signal as
%   stage 1 makes it (the sign-flipped mean of its sources with
%   S.scout_function 'mean'), and 'vertex_mean', the mean of its sources'
%   PSDs. In the signal, sources of opposite or shifted phase cancel; in
%   the mean of the sources' power they do not, so the ratio of the two
%   band powers is at most 1 and is 1 when the region's sources are
%   coherent. The bound holds for the linear scout functions, whose weights
%   have a norm of at most 1/sqrt(n) for n sources: 'mean' (signs of 1/n:
%   Cauchy-Schwarz) and 'pca' (Brainstorm's leading eigenvector scaled by
%   1/sqrt(n), with either orientation: its power is at most the largest
%   eigenvalue of the sources' cross-spectrum over n, the mean power at
%   most their trace over n). With 'max', 'power' or 'rms' the region's
%   signal is no weighted sum of its sources and the ratio can exceed 1,
%   which the log line says. A region whose
%   group difference or correlation depends on which of the two is used
%   holds sources that do not act together.
%   One row per inverse x region x band (x comparison of S.comparisons):
%     ratio_median, ratio_q1, ratio_q3   the band power of the signal over
%       the mean of the sources' band power, over the recordings
%     r_absolute, r_relative, r_periodic   Pearson's r over the recordings
%       between the two (log10 absolute power, relative power, power above
%       the 1/f fit: psd_measures)
%     g_<measure>_signal, g_<measure>_vertex_mean   Hedges' g of the
%       comparison (hedges_g, without covariates; a paired comparison:
%       g_av, a group x change comparison: the g of the changes,
%       psd_group_g) with each of the two: descriptive, not tested
%   Written to <out>/region_power_check.csv; with S.figures, the median
%   ratio on the cortex, figures/region_power_check_<inverse>.png (colours
%   from 0 to 1, or to the largest ratio when one is above 1: scout
%   functions 'max', 'power', 'rms'). The g are on the recordings the
%   tests use (psd_groups). The log
%   gives each inverse's median ratio per band and its five lowest regions.
%   The resolution of the region signals (psd_point_spread: the inverse,
%   the leadfield and the scout function, not the activity; with LCMV or
%   'pca', also the recording's covariance), one row per
%   inverse x region, over the recordings, in <out>/region_point_spread.csv:
%     n_sources                          the region's sources
%     own_share_median, _q1, _q3         the share of the region's signal
%       that comes from its own sources, every source of the cortex active
%       independently (1: none from elsewhere; low: mostly leakage)
%     rank_focal_median                  one source at the region's centre:
%       the rank of the region's own signal power among all regions' (1:
%       the strongest)
%     rank_whole_median                  all its sources active together:
%       the same rank
%     kept_whole_median, _q1, _q3        what is left of that activity in
%       the region's own signal after cancellation (1: nothing cancels)
%   with S.figures, figures/region_point_spread_<inverse>.png (own_share
%   and kept_whole on the cortex, both shares from 0 to 1); the log gives
%   the median share and the
%   five lowest regions, how many regions' central source shows most in
%   another region, the regions whose whole-region activity does, and the
%   five that cancel most. These describe the region signals, as stage 1
%   makes them, not the analysed power when S.psd.region_spectra =
%   'vertex_mean' (the mean of its sources' power: their signs cannot
%   cancel there, and the leakage is each source's). So the power of a region, and the regions
%   named for a state, describe the region signals: a focal source can
%   show most in a neighbouring region, and a large folded region active
%   as a whole can almost vanish from its own signal.
C = table();
k_src = find(strcmp({L.level}, 'source') & ~arrayfun(@(x) isempty(x.check), L));
if isempty(k_src), return; end
o = S.psd;
T = [];
try
    T = read_subject_table(S);
catch
end
bands = string({o.bands.name});
rows = {};
sp = {};
for k = k_src
    Lk = L(k);
    if isfield(Lk.check, 'spread')
        sp{end + 1} = spread_summary(S, Lk, out); %#ok<AGROW>
    end
    sig = Lk.check.signal;  vm = Lk.check.vertex_mean;
    ratio = 10 .^ (sig.absolute - vm.absolute);      % recordings x regions x bands
    Gr = psd_groups(S, T, Lk);
    if isempty(S.comparisons) || isempty(T), Gr = Gr([]); end
    K = numel(Lk.units);
    for b = 1:numel(bands)
        q = quantile(ratio(:, :, b), [0.25 0.5 0.75], 1);   % 3 x regions
        r = nan(K, 3);
        meas = {'absolute', 'relative', 'periodic'};
        for j = 1:3
            for u = 1:K
                r(u, j) = corr_ok(sig.(meas{j})(:, u, b), vm.(meas{j})(:, u, b));
            end
        end
        base = table(repmat(string(Lk.inverse), K, 1), string(Lk.units(:)), repmat(bands(b), K, 1), ...
            q(2, :)', q(1, :)', q(3, :)', r(:, 1), r(:, 2), r(:, 3), 'VariableNames', {'inverse', 'region', ...
            'band', 'ratio_median', 'ratio_q1', 'ratio_q3', 'r_absolute', 'r_relative', 'r_periodic'});
        if isempty(Gr)
            rows{end + 1} = base; %#ok<AGROW>
            continue
        end
        for c = 1:numel(Gr)
            X = base;
            X.comparison = repmat(Gr(c).name, K, 1);
            for j = 1:3
                for kind = ["signal", "vertex_mean"]
                    V = Lk.check.(kind).(meas{j})(:, :, b);
                    g = nan(K, 1);
                    if ~strcmp(Gr(c).kind, 'groups')     % paired: g_av; change: g of the changes
                        g = psd_group_g(Gr(c), V)';
                    else
                        for u = 1:K
                            a = V(Gr(c).in(:, 1), u);  z = V(Gr(c).in(:, 2), u);
                            a = a(~isnan(a));  z = z(~isnan(z));
                            if numel(a) >= 2 && numel(z) >= 2, g(u) = hedges_g(a, z); end
                        end
                    end
                    X.("g_" + meas{j} + "_" + kind) = g;
                end
            end
            rows{end + 1} = X; %#ok<AGROW>
        end
    end
    med = squeeze(median(median(ratio, 1, 'omitnan'), 2, 'omitnan'));
    reg = median(median(ratio, 1, 'omitnan'), 3, 'omitnan');
    [~, lo] = sort(reg(:));
    lo = lo(1:min(5, K));
    bound = '';                                   % the bound ratio <= 1 holds for 'mean' and 'pca' only
    if ~any(strcmpi(S.scout_function, {'mean', 'pca'}))
        bound = sprintf(' (scout function ''%s'': the ratio is not bounded by 1)', S.scout_function);
    end
    fprintf(['Region power check (%s): band power of the region signal / mean of its sources'' power, ' ...
        'median over recordings and regions: %s; lowest regions: %s%s\n'], Lk.inverse, ...
        strjoin(compose('%s %.2f', bands(:), med(:)), ', '), ...
        strjoin(compose('%s %.2f', string(Lk.units(lo))', reg(lo)'), ', '), bound);
    if S.figures
        try
            check_figure(S, Lk, squeeze(median(ratio, 1, 'omitnan')), bands, fullfile(out, 'figures'));
        catch err
            fprintf(2, 'Region power check figure (%s) failed: %s\n', Lk.inverse, err.message);
        end
    end
end
C = vertcat(rows{:});
writetable(C, fullfile(out, 'region_power_check.csv'));
sp = vertcat(sp{:});
if ~isempty(sp), writetable(sp, fullfile(out, 'region_point_spread.csv')); end
end

function T = spread_summary(S, Lk, out)
% the regions' point spread over the recordings (one row per region), its
% log lines and figure; empty without values (a scout function that is
% not linear)
T = table();
P = Lk.check.spread;
if all(isnan(P.own_share(:))), return; end
K = numel(Lk.units);
q = @(x, p) quantile(x, p, 1)';
T = table(repmat(string(Lk.inverse), K, 1), string(Lk.units(:)), median(P.n_sources, 1, 'omitnan')', ...
    q(P.own_share, 0.5), q(P.own_share, 0.25), q(P.own_share, 0.75), median(P.rank_focal, 1, 'omitnan')', ...
    median(P.rank_whole, 1, 'omitnan')', q(P.kept_whole, 0.5), q(P.kept_whole, 0.25), q(P.kept_whole, 0.75), ...
    'VariableNames', {'inverse', 'region', 'n_sources', 'own_share_median', 'own_share_q1', 'own_share_q3', ...
    'rank_focal_median', 'rank_whole_median', 'kept_whole_median', 'kept_whole_q1', 'kept_whole_q3'});
[~, lo] = sort(T.own_share_median);  lo = lo(1:min(5, K));
[~, kc] = sort(T.kept_whole_median);  kc = kc(1:min(5, K));
nf = T.rank_focal_median > 1;  nw = T.rank_whole_median > 1;
fprintf(['Region point spread (%s; descriptive): share of each region''s signal from its own sources, median ' ...
    '%.2f (regions %.2f to %.2f), lowest: %s; a source at a region''s centre shows most in another region for ' ...
    '%d of %d regions, the whole region active together for %d (%s); most cancelled when active as a whole: %s\n'], ...
    Lk.inverse, median(T.own_share_median, 'omitnan'), min(T.own_share_median), max(T.own_share_median), ...
    strjoin(compose('%s %.2f', T.region(lo), T.own_share_median(lo)), ', '), nnz(nf), K, nnz(nw), ...
    list_or_none(compose('%s rank %g', T.region(nw), T.rank_whole_median(nw))), ...
    strjoin(compose('%s %.2f', T.region(kc), T.kept_whole_median(kc)), ', '));
if S.figures
    try
        spread_figure(S, Lk, [T.own_share_median, T.kept_whole_median], fullfile(out, 'figures'));
    catch err
        fprintf(2, 'Region point spread figure (%s) failed: %s\n', Lk.inverse, err.message);
    end
end
end

function t = list_or_none(c)
if isempty(c), t = 'none'; else, t = strjoin(c, ', '); end
end

function r = corr_ok(x, y)
ok = ~isnan(x) & ~isnan(y);
r = NaN;
if nnz(ok) >= 3 && std(x(ok)) > 0 && std(y(ok)) > 0, r = corr(x(ok), y(ok)); end
end

function check_figure(S, Lk, R, bands, fig_dir)
% the median ratio (regions x bands) on the cortex, one row per band
if ~isfolder(fig_dir), mkdir(fig_dir); end
geo = cortex_geometry(S, Lk);
R = reshape(R, numel(Lk.units), []);
views = {'left lateral', 'left medial', 'right medial', 'right lateral', 'dorsal', 'ventral'};
names = [views(1:4), {'dorsal (L | R)', 'ventral (R | L)'}];
nv = numel(views);  nb = numel(bands);
cmap = parula(256);
% colours from 0 to 1, the bound of the linear scout functions ('mean',
% 'pca'); with 'max', 'power' or 'rms' the ratio can exceed 1: up to the
% largest, not clipped at 1
top = 1;
if ~any(strcmpi(S.scout_function, {'mean', 'pca'})), top = max([1; R(:)], [], 'omitnan'); end
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 nv * 215 + 80, 190 * nb + 60]);
tl = tiledlayout(fig, nb, nv, 'TileSpacing', 'tight', 'Padding', 'compact');
tl.OuterPosition = [0.03 0 0.97 1];                    % a left margin for the rows' names
for b = 1:nb
    vtx = nan(size(geo.V, 1), 1);
    in = geo.region > 0;
    vtx(in) = R(geo.region(in), b);
    for v = 1:nv
        ax = nexttile(tl);
        cortex_view(ax, geo, struct('vertex', vtx), [0 top], cmap, views{v});
        if v == 1, row_label(ax, bands(b)); end
        if b == 1, title(ax, names{v}, 'FontSize', 8, 'FontWeight', 'normal'); end
    end
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = 'signal / mean of the sources'' power';
note = '1: the region''s sources act together; low: they cancel in the region''s signal';
if top > 1
    note = [note sprintf('; above 1 (up to %.2f): scout function ''%s'', not bounded by 1', top, S.scout_function)];
end
title(tl, {sprintf('%s: band power of each region''s signal over the mean of its sources'' power (median over recordings)', ...
    Lk.inverse), note}, 'FontSize', 10, 'Interpreter', 'none');
exportgraphics(fig, fullfile(fig_dir, sprintf('region_power_check_%s.png', Lk.inverse)), 'Resolution', 150);
close(fig);
end

function spread_figure(S, Lk, V, fig_dir)
% own_share and kept_whole (regions x 2) on the cortex, one row each
if ~isfolder(fig_dir), mkdir(fig_dir); end
geo = cortex_geometry(S, Lk);
views = {'left lateral', 'left medial', 'right medial', 'right lateral', 'dorsal', 'ventral'};
names = [views(1:4), {'dorsal (L | R)', 'ventral (R | L)'}];
rows = {'own share', {'kept when active', 'as a whole'}};
nv = numel(views);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 nv * 215 + 80, 190 * 2 + 70]);
tl = tiledlayout(fig, 2, nv, 'TileSpacing', 'tight', 'Padding', 'compact');
tl.OuterPosition = [0.03 0 0.97 1];
for b = 1:2
    vtx = nan(size(geo.V, 1), 1);
    in = geo.region > 0;
    vtx(in) = V(geo.region(in), b);
    for v = 1:nv
        ax = nexttile(tl);
        cortex_view(ax, geo, struct('vertex', vtx), [0 1], parula(256), views{v});   % shares: 0 to 1
        if v == 1, row_label(ax, rows{b}); end
        if b == 1, title(ax, names{v}, 'FontSize', 8, 'FontWeight', 'normal'); end
    end
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = 'share (1: all its own; nothing cancelled)';
title(tl, {sprintf('%s: how much of each region''s signal comes from its own sources (median over recordings; descriptive)', ...
    Lk.inverse), ['own share: every source of the cortex active independently (1: nothing from elsewhere); ' ...
    'kept: the region active as a whole, after cancellation in its signal (1: nothing cancels)']}, ...
    'FontSize', 10, 'Interpreter', 'none');
exportgraphics(fig, fullfile(fig_dir, sprintf('region_point_spread_%s.png', Lk.inverse)), 'Resolution', 150);
close(fig);
end

function row_label(ax, name)
% the row's name, vertical, left of its first view (in the figure's left margin)
text(ax, -0.02, 0.5, name, 'Units', 'normalized', 'Rotation', 90, 'FontSize', 9, 'FontWeight', 'bold', ...
    'Interpreter', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
