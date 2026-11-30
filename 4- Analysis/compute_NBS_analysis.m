function [R, E] = compute_NBS_analysis(S, D, k, T, nodes, Gatlas, out, which_static)
%COMPUTE_NBS_ANALYSIS The edges of one static measure, per group comparison: NBS, network enrichment, edge table.
%   [R, E] = compute_NBS_analysis(S, D, k, T, nodes, Gatlas, out, which_static)
%   with D from load_static (D.conn: the whole recording, or the mean of the
%   windows), k the measure, T the subject table rows of D's recordings,
%   nodes and Gatlas the network table rows and atlas_regions of the
%   regions (may be empty), out the output folder (NBS/<tag> of the
%   analysis folder) and which_static 'full' or 'window_mean' (the suffix
%   of the file names). Called by static_analysis. For each comparison of
%   S.comparisons, on the recordings of its two groups with the covariates
%   S.covariates (those usable for them, usable_covariates), without the
%   recordings for which the measure could not be computed (NaN edges, a
%   warning names them):
%   - network-based statistic (Zalesky et al. 2010) with the NBS 1.2
%     toolbox's NBSstats:
%     design [1, A, covariates] (ANCOVA with S.covariates), Welch-type G of
%     every edge (welch_G: each group's residual variance on its own;
%     Welch's t without covariates; NBSglm's pooled-variance t is liberal
%     with unequal groups) as z on its own Aspin-Welch degrees of
%     freedom, in the data and in every permutation (t_to_z, as PALM),
%     its null from the residuals of the model without the group, permuted
%     (S.group_test 'permutation', the default: Freedman-Lane, as NBSglm)
%     or times random signs, one per recording and draw ('sign_flip':
%     PALM's -ise, Winkler et al. 2014), the same draw for every edge
%     (with a group more variable than the other, permutations gave a
%     family-wise error up to 0.19 at 0.05 with normal values, sign flips
%     0.03-0.05; with skewed values (10 + 30) sign flips gave 0.12 even with equally
%     variable groups, permutations 0.045: docs/validation.md), primary threshold S.nbs.thresh (3.1, on z), component size = number
%     of edges ('extent') or summed statistic above threshold
%     ('intensity'), both contrasts A > B and B > A, S.nbs.perms
%     permutations with a fixed seed; every component reported with
%     its p = (1 + permutations whose largest component is at least as
%     large) / (perms + 1) (NBS 1.2 reports b / perms, which can be 0),
%     and p_both = min(1, 2p): each direction is tested at its
%     own alpha, so the error over the two is up to 2 alpha; p_both is the
%     one to compare with alpha;
%   - network enrichment (network_enrichment): which networks and pairs of
%     networks concentrate the edge statistics, against random and spin
%     (rotated) network labels;
%   - every edge's group means, difference, G and its z (those of the NBS
%     test: with blocks, its variance groups; given_statistics).
%   With S.exchangeability_blocks, permutations within the blocks and a
%   variance group per group x block (welch_G with labels, PALM's -eb and
%   -vg; sign flips need no blocks: each recording is flipped on its own).
%   A paired comparison (pair_by, comparison_units): the differences A - B
%   of each subject's two recordings, their one-sample t per edge as z,
%   its null from sign flips of the differences (paired_sign_draws: every
%   pattern when 2^n - 1 <= S.nbs.perms), the same draw for every edge (NBS's
%   GLM.exchange with one block per subject; perm_paired_maxT; with the
%   comparison's own covariates, the t of the intercept by Freedman-Lane
%   sign flips, approximate); mean_A and mean_B over the pairs, G the
%   edge's t. A group x change comparison (pair_by and change): each
%   subject's change (change{1} - change{2}) compared between groups A and
%   B as above (Welch-type G, S.covariates as their values or changes,
%   unit_covariates); mean_A and mean_B are the groups' mean changes.
%   Writes in out: NBS_<which>.csv (components: comparison, contrast,
%   component, n_edges, n_nodes, p, p_both, regions), NBS_<which>.mat,
%   enrichment_<which>.csv and edges_<comparison>_<which>.csv; figures of
%   the edge statistics and of the components with p_both < S.alpha
%   (S.figures: a connectogram and a brain view).
%   R: the NBS table; E: the enrichment table.
if nargin < 8 || isempty(which_static), which_static = 'full'; end
n = numel(D.roi_labels);
nr = numel(D.ids);
W = reshape(D.conn(k, :, :, :), n, n, nr);
ind_upper = find(triu(true(n), 1));                % edge order of NBSstats
y = reshape(W, n * n, nr)';
y = y(:, ind_upper);
not_computed = any(isnan(y), 2);                   % the measure not computed for these recordings: left out
if any(not_computed)
    warning('compute_NBS_analysis:not_computed', ['NBS of %s: %d recording(s) without this measure (NaN edges) ' ...
        'left out: %s'], D.measures{k}, nnz(not_computed), strjoin(string(D.ids(not_computed)), ', '));
end
[Z, znames] = covariate_matrix(T, S.covariates, S.categorical_covariates);
rows = {};
E = table();
nbs = struct('comparison', {}, 'contrast', {}, 'components', {}, 'p', {}, 'n', {}, 'covariates', {});
if ~isfolder(out), mkdir(out); end
blocks = '';
if isfield(S, 'exchangeability_blocks'), blocks = S.exchangeability_blocks; end
for c = 1:numel(S.comparisons)
    cmp = S.comparisons(c);
    kind = 'groups';
    if isfield(cmp, 'pair_by') && ~isempty(cmp.pair_by)
        kind = 'paired';
        if isfield(cmp, 'change') && ~isempty(cmp.change), kind = 'change'; end
    end
    if strcmp(kind, 'groups')
        inA = select_subjects(T, cmp.A);
        inB = select_subjects(T, cmp.B);
        if any(inA & inB), error('compute_NBS_analysis:comparison', '%s: subjects in both groups', cmp.name); end
    end
    [~, U] = evalc('comparison_units(T, cmp, blocks, S.id_column)');   % its notes: given by the feature families
    names = split(regexprep(string(cmp.name), '\s*\([^()]*\)$', ''), " - ");   % 'active - sham (change T1 - T0)'
    if numel(names) ~= 2, names = ["A"; "B"]; end
    contrasts = {sprintf('%s > %s', names(1), names(2)), 1; sprintf('%s > %s', names(2), names(1)), -1};
    enrich = struct('n_perm', S.enrichment.n_perm, 'seed', S.seed);
    zused = {};
    if strcmp(kind, 'groups')
        inAB = inA | inB;
        Zk = nan(nr, 0);
        if ~isempty(Z)
            [Zc, zused] = usable_covariates(Z(inAB, :), znames, ['NBS ' cmp.name], double(inA(inAB)));
            Zk = nan(nr, size(Zc, 2));  Zk(inAB, :) = Zc;
        end
        sel = inAB & all(~isnan(Zk), 2) & ~not_computed;
        if nnz(inA & sel) < 2 || nnz(inB & sel) < 2
            warning('compute_NBS_analysis:n', 'NBS %s skipped: fewer than 2 recordings in a group with the covariates', cmp.name);
            continue
        end
        if ~isempty(zused) && any(inAB & ~sel)       % recordings left out after the covariates were chosen (a
            [Zc, zused] = usable_covariates(Zk(sel, :), zused, ['NBS ' cmp.name], double(inA(sel)));   % missing
            Zk = nan(nr, size(Zc, 2));  Zk(sel, :) = Zc;   % value, a measure not computed): chosen again on
        end                                          % the recordings used, so the design keeps its full rank
        X = [ones(nnz(sel), 1), double(inA(sel)), Zk(sel, :)];
        cvec = [0; 1; zeros(size(X, 2) - 2, 1)];
        blk = [];
        if ~isempty(U.blocks), b = zeros(nr, 1); b(U.rows) = U.blocks; blk = b(sel); end
        [G, gobs] = welch_perm_stats(X, y(sel, :), cvec, inA(sel), S.nbs.perms, S.seed, S.group_test, blk);
        enrich = given_statistics(enrich, G, gobs, n, ind_upper);   % the test's own (variance groups of the blocks)
        [P, stat, Gm] = network_enrichment(W(:, :, sel), X, inA(sel), nodes, Gatlas, enrich);
        mA = mean(W(:, :, inA & sel), 3);  mB = mean(W(:, :, inB & sel), 3);
        n_ab = [nnz(inA & sel), nnz(inB & sel)];
    else                                         % paired or change: each unit's two recordings
        if strcmp(kind, 'paired')
            [Zr, rn] = covariate_matrix(T, paired_covariates(cmp), S.categorical_covariates);
            grp = [];
        else
            Zr = Z;  rn = znames;
            if isempty(Zr), Zr = nan(nr, 0); end
            grp = U.isA;
        end
        [Zu, un] = unit_covariates(U, Zr, rn);
        ok = ~not_computed(U.row1) & ~not_computed(U.row0);
        if ~isempty(Zu)
            g0 = [];  if ~isempty(grp), g0 = double(grp(ok)); end
            [Zc, zused] = usable_covariates(Zu(ok, :), un, ['NBS ' cmp.name], g0);
            Zu = nan(numel(ok), size(Zc, 2));  Zu(ok, :) = Zc;
            ok = ok & all(~isnan(Zu), 2);
        else
            Zu = nan(numel(ok), 0);
        end
        if (strcmp(kind, 'paired') && nnz(ok) < 3 + size(Zu, 2)) || ...
                (strcmp(kind, 'change') && (nnz(grp & ok) < 2 || nnz(~grp & ok) < 2))
            warning('compute_NBS_analysis:n', 'NBS %s skipped: too few subjects with both recordings', cmp.name);
            continue
        end
        Wd = W(:, :, U.row1(ok)) - W(:, :, U.row0(ok));
        Dy = y(U.row1(ok), :) - y(U.row0(ok), :);
        if strcmp(kind, 'paired')
            [G, tobs] = paired_perm_stats(Dy, Zu(ok, :), ~endsWith(string(zused), " (change)"), S.nbs.perms, S.seed);
            stat = zeros(n);  Gm = stat;
            stat(ind_upper) = G(1, :);  Gm(ind_upper) = tobs;
            enrich.stat = stat;  enrich.G = Gm;
            [P, stat, Gm] = network_enrichment(Wd, ones(nnz(ok), 1), [], nodes, Gatlas, enrich);
            mA = mean(W(:, :, U.row1(ok)), 3);  mB = mean(W(:, :, U.row0(ok)), 3);
            n_ab = [nnz(ok), nnz(ok)];
        else
            X = [ones(nnz(ok), 1), double(grp(ok)), Zu(ok, :)];
            cvec = [0; 1; zeros(size(X, 2) - 2, 1)];
            blk = [];
            if ~isempty(U.blocks), blk = U.blocks(ok); end
            [G, gobs] = welch_perm_stats(X, Dy, cvec, grp(ok), S.nbs.perms, S.seed, S.group_test, blk);
            enrich = given_statistics(enrich, G, gobs, n, ind_upper);
            [P, stat, Gm] = network_enrichment(Wd, X, grp(ok), nodes, Gatlas, enrich);
            mA = mean(Wd(:, :, grp(ok)), 3);  mB = mean(Wd(:, :, ~grp(ok)), 3);
            n_ab = [nnz(grp & ok), nnz(~grp & ok)];
        end
    end
    K = size(G, 1) - 1;                          % permutations (paired: the sign patterns drawn)
    for d = 1:2
        nbs_size = 'Extent';
        if strcmpi(S.nbs.size, 'intensity'), nbs_size = 'Intensity'; end   % NBSstats: exact, case-sensitive
        STATS = struct('thresh', S.nbs.thresh, 'alpha', 1, 'N', n, 'test_stat', G * contrasts{d, 2}, 'size', nbs_size);
        [~, n_cnt, con_mat, pval] = evalc('NBSstats(STATS)');   % quiet: NBSstats prints a line per permutation
        pval = (round(pval * K) + 1) / (K + 1);   % b / K -> (b + 1) / (K + 1)
        for m = 1:n_cnt
            A = con_mat{m} | con_mat{m}';
            reg = find(any(A, 1));
            rows(end + 1, :) = {string(cmp.name), string(contrasts{d, 1}), m, nnz(triu(A, 1)), numel(reg), ...
                pval(m), min(1, 2 * pval(m)), strjoin(string(D.roi_labels(reg)), '; ')}; %#ok<AGROW>
        end
        nbs(end + 1) = struct('comparison', cmp.name, 'contrast', contrasts{d, 1}, 'components', {con_mat}, ...
            'p', pval, 'n', n_ab, 'covariates', {zused}); %#ok<AGROW>
    end
    % where the difference lies: networks against random and spin labels (network_enrichment, above)
    if height(P)
        P = addvars(P, repmat(string(cmp.name), height(P), 1), 'Before', 1, 'NewVariableNames', 'comparison');
        E = [E; P]; %#ok<AGROW>
    end
    % every edge
    [ii, jj] = find(tril(true(n), -1));
    lin = sub2ind([n n], ii, jj);
    lbl = string(D.roi_labels(:));
    Te = table(lbl(ii), lbl(jj), mA(lin), mB(lin), mA(lin) - mB(lin), Gm(lin), stat(lin), ...
        'VariableNames', {'region_a', 'region_b', 'mean_A', 'mean_B', 'difference', 'G', 'z'});
    Te = sortrows(Te, 'z', 'descend', 'ComparisonMethod', 'abs');
    writetable(Te, fullfile(out, ['edges_' file_name(cmp.name) '_' which_static '.csv']));
    if S.figures
        edge_figures(S, D, stat, nodes, Gatlas, nbs(end - 1:end), rows, cmp.name, contrasts, out, which_static);
    end
end
vars = {'comparison', 'contrast', 'component', 'n_edges', 'n_nodes', 'p', 'p_both', 'regions'};
if isempty(rows)
    R = cell2table(cell(0, numel(vars)), 'VariableNames', vars);
else
    R = cell2table(rows, 'VariableNames', vars);
end
writetable(R, fullfile(out, ['NBS_' which_static '.csv']));
if height(E), writetable(E, fullfile(out, ['enrichment_' which_static '.csv'])); end
ids = D.ids; roi_labels = D.roi_labels; settings_nbs = S.nbs; covariates = znames; measure = D.measures{k}; %#ok<NASGU>
save(fullfile(out, ['NBS_' which_static '.mat']), 'nbs', 'ids', 'roi_labels', 'settings_nbs', 'covariates', 'measure');
end

function [T, g_obs] = welch_perm_stats(X, Y, c, grp, perms, seed, null, blocks)
% (perms + 1) x edges, as NBSglm's test_stat: the Welch-type G of contrast c
% (welch_G) as z on its own Aspin-Welch degrees of freedom (t_to_z, as
% PALM) for the data (first row) and for perms draws of the residuals of
% the model without the contrasted column (Freedman-Lane): times random
% signs, one per recording ('sign_flip', PALM's -ise), or permuted
% ('permutation'); the same draw for every edge. blocks (optional, block
% numbers): permutations within blocks (block_permutations) and variance
% groups = group x block, as perm_ancova_maxT; g_obs: the data's G (1 x
% edges)
if nargin < 8, blocks = []; end
vg = grp;
if ~isempty(blocks), vg = 2 * blocks(:) - 1 + double(grp(:)); end
X0 = X(:, c == 0);
fit0 = X0 * (X0 \ Y);
r0 = Y - fit0;
rs = RandStream('mrg32k3a', 'Seed', seed);
n = size(Y, 1);
T = zeros(perms + 1, size(Y, 2));
[g, ~, df] = welch_G(Y, X, c, vg);
T(1, :) = t_to_z(g, df);
g_obs = g;
for i = 1:perms
    if strcmp(null, 'sign_flip')
        Ystar = fit0 + r0 .* (2 * (rand(rs, n, 1) > 0.5) - 1);
    elseif isempty(blocks)
        Ystar = fit0 + r0(randperm(rs, n), :);
    else
        Ystar = fit0 + r0(block_permutations(rand(rs, n, 1), blocks), :);
    end
    [g, ~, df] = welch_G(Ystar, X, c, vg);
    T(i + 1, :) = t_to_z(g, df);
end
T(isnan(T)) = 0;                                 % as NBSglm: an undefined edge is not suprathreshold
end

function enrich = given_statistics(enrich, G, g_obs, n, ind_upper)
% the edge statistics of the NBS test (its first row, z, and the data's G)
% for network_enrichment and the edge figures: with exchangeability blocks
% the test's variance groups are group x block, which network_enrichment
% does not recompute (without blocks the same values)
stat = zeros(n);  Gm = stat;
g_obs(isnan(g_obs)) = 0;
stat(ind_upper) = G(1, :);  Gm(ind_upper) = g_obs;
enrich.stat = stat;  enrich.G = Gm;
end

function [T, t_obs] = paired_perm_stats(D, Z, centre, perms, seed)
% (draws + 1) x edges, as welch_perm_stats, for a paired comparison: the
% one-sample t of the differences D (pairs x edges) as z on its df (t_to_z),
% the data first, then every draw of paired_sign_draws (exhaustive when
% 2^n - 1 <= perms); with covariates Z (centred where centre), the t of the
% intercept by Freedman-Lane sign flips (perm_paired_maxT's test, edges at
% once); t_obs: the data's t (1 x edges)
n = size(D, 1);
F = paired_sign_draws(n, perms, seed);
q = size(Z, 2);
if q > 0
    Z(:, centre) = Z(:, centre) - mean(Z(:, centre), 1);
    X1 = [ones(n, 1), Z];
    fit0 = Z * (Z \ D);
    r0 = D - fit0;
    [Q, Rq] = qr(X1, 0);
    Ri = Rq \ eye(size(Rq));
    v11 = sum(Ri(1, :) .^ 2);
end
df = n - 1 - q;
T = zeros(size(F, 2) + 1, size(D, 2));
for i = 0:size(F, 2)
    if q == 0
        Ds = D;
        if i > 0, Ds = D .* F(:, i); end
        t = mean(Ds, 1) ./ (std(Ds, 0, 1) / sqrt(n));
    else
        Ds = D;
        if i > 0, Ds = fit0 + r0 .* F(:, i); end
        B = Rq \ (Q' * Ds);
        res = Ds - X1 * B;
        t = B(1, :) ./ sqrt(sum(res .^ 2, 1) / df * v11);
    end
    if i == 0, t_obs = t; end
    T(i + 1, :) = t_to_z(t, repmat(df, size(t)));
end
T(isnan(T)) = 0;                                 % as NBSglm: an undefined edge is not suprathreshold
t_obs(isnan(t_obs)) = 0;
end

function c = paired_covariates(cmp)
% a paired comparison's own covariates (none by default)
c = {};
if isfield(cmp, 'covariates') && ~isempty(cmp.covariates), c = cellstr(cmp.covariates); end
end

function edge_figures(S, D, stat, nodes, Gatlas, nbs, rows, cname, contrasts, out, which_static)
% the edge statistics as a matrix ordered by network; the components with
% p_both < alpha as a connectogram and a brain view
n = numel(D.roi_labels);
[lab, nets] = network_assignment(nodes);
order = 1:n;
if ~isempty(nets)
    [~, g] = ismember(lab, [nets; "Other"]);
    [~, order] = sort(g);
end
stem = fullfile(out, [file_name(cname) '_' which_static]);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 640 560]);
ax = axes(fig);
lim = max(abs(stat(:)));
if lim == 0, lim = 1; end
imagesc(ax, stat(order, order), [-lim lim]);
axis(ax, 'square');
colormap(ax, diverging_map());
cb = colorbar(ax);
cb.Label.String = 'z of the edge statistic, A - B';   % Welch-type G; paired: the t of the differences
title(ax, sprintf('%s: edge statistics', cname), 'Interpreter', 'none');
if ~isempty(nets)
    hold(ax, 'on');
    lg = lab(order);
    for a = 1:numel(nets)
        m = find(lg == nets(a));
        if isempty(m), continue; end
        rectangle(ax, 'Position', [m(1) - 0.5, m(1) - 0.5, numel(m), numel(m)], 'EdgeColor', [0.2 0.2 0.2]);
    end
    centre = arrayfun(@(a) mean(find(lg == a)), nets);
    ok = ~isnan(centre);
    set(ax, 'XTick', centre(ok), 'XTickLabel', nets(ok), 'YTick', centre(ok), 'YTickLabel', nets(ok));
else
    set(ax, 'XTick', [], 'YTick', []);
end
exportgraphics(fig, [stem '_edges.png']);
close(fig);
if isempty(nodes) || isempty(rows), return; end
flab = repmat("Other", n, 1);                         % the networks drawn ("Other": none, grey)
if ~isempty(lab), flab = network_labels(lab); end
ec = edge_colours();
R = cell2table(rows, 'VariableNames', {'comparison', 'contrast', 'component', 'n_edges', 'n_nodes', 'p', 'p_both', 'regions'});
for d = 1:numel(nbs)
    hits = find(R.comparison == string(cname) & R.contrast == string(contrasts{d, 1}) & R.p_both < S.alpha);
    for h = hits'
        A = double(nbs(d).components{R.component(h)});
        A = (A | A') .* stat;
        brain = ~isempty(Gatlas.vertices) && all(ismember({'x_mni', 'y_mni', 'z_mni'}, nodes.Properties.VariableNames));
        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 560 + 540 * brain 420]);
        tl = tiledlayout(fig, 1, 1 + brain, 'TileSpacing', 'compact');   % no empty half without a brain view
        circular_graph(nexttile(tl), A, nodes, char(network_column(nodes)), 'signed');
        if brain
            glass_brain(nexttile(tl), Gatlas, [nodes.x_mni, nodes.y_mni, nodes.z_mni], A, ...
                network_colours(flab), 'top', 'signed');
        end
        title(tl, sprintf('%s, %s: component %d, %d edges, p = %.4f (both directions %.4f)', cname, ...
            contrasts{d, 1}, R.component(h), R.n_edges(h), R.p(h), R.p_both(h)), 'Interpreter', 'none');
        network_legend(fig, unique(flab, 'stable'), {ec.positive, sprintf('edge z > 0 (%s)', cname); ...
            ec.negative, sprintf('edge z < 0 (%s)', cname)}, nodes, ...
            ['Each half of a circle is one hemisphere; its regions are grouped by their own network ' ...
            'and ordered front to back, so mirrored positions need not hold the same region.']);
        exportgraphics(fig, sprintf('%s_NBS_%d_component_%d.png', stem, d, R.component(h)));
        close(fig);
    end
end
end

function c = network_column(nodes)
[~, ~, c] = network_assignment(nodes);
end

function m = diverging_map()
% blue - white - red, 256 steps
t = linspace(0, 1, 128)';
blue = [0.13 0.40 0.67];  red = [0.70 0.09 0.17];
m = [blue + t * (1 - blue); 1 - t * (1 - red)];
end

function f = file_name(name)
% a comparison's name in a file name: 'patient - control' -> 'patient_control'
f = regexprep(char(name), '[^A-Za-z0-9]+', '_');
f = regexprep(f, '^_|_$', '');
end
