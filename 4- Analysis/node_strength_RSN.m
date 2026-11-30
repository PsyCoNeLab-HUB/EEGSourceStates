function P = node_strength_RSN(S, tag)
%NODE_STRENGTH_RSN Which resting-state networks stand out in each state.
%   P = node_strength_RSN(S, tag) for the mean connectivity of each state's
%   windows (CAT_IC_dyn_<tag>.mat). Details:
%   - networks: Yeo et al. (2011) 7 networks, each DK region assigned by
%     vertex overlap with Schaefer et al. (2018) (DK68_networks.csv,
%     rsn_yeo7); an earlier anatomical assignment (cellfile_node, rsn_lab),
%     which has primary visual and auditory cortex in "Other", is reported too;
%     any other assignment column of S.network_table named rsn_* is used as well;
%   - a network's score is the mean connectivity
%     INSIDE the network, compared with 10,000 random sets of regions of
%     the same size (z, p), so networks of any size are judged alike; and,
%     because neighbouring regions are more connected (leakage, distance),
%     also with 10,000 spatially compact random sets (a random region and
%     its q - 1 nearest regions, MNI centroids: z_compact, p_compact), so a
%     network is not favoured only for being compact (e.g. visual cortex).
%     q values (FDR) are given over all networks x states of an assignment;
%     a network table without MNI centroids (x_mni, y_mni, z_mni) gives the
%     random-set comparison only;
%     the mean whole-brain node strength of each network's nodes is
%     reported too (node_strength_mean);
%   - regions matched to the table by label; any number of regions; state
%     order from the file; "Other", a blank cell and "other" in any case
%     (network_labels, as the figures) are no network and left out; an
%     assignment without a network of 2 or more regions is left out.
%   Writes RSN_profile_<tag>.csv and, with S.figures, a bar figure per
%   assignment (BNS_RSN_<assignment>_<tag>.png: the z of each network in
%   each state, on the same axis in every panel; orange where q < S.alpha).
%   A figure that fails stops the function only once the table is
%   written, with the error node_strength_RSN:figure (run_statistics lists
%   it as a figure failure).
R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results');
M = R.results.mean_wpli_maps;
nodes = load_network_table(S, R.results.roi_labels);
P = table();
if isempty(nodes), return; end
n = size(M, 1);
out = fullfile(analysis_dir(S), 'Network visualization', tag);
if ~isfolder(out), mkdir(out); end
rs = RandStream('mrg32k3a', 'Seed', S.seed);
has_xyz = all(ismember({'x_mni', 'y_mni', 'z_mni'}, nodes.Properties.VariableNames));
if has_xyz
    xyz = [nodes.x_mni, nodes.y_mni, nodes.z_mni];
    D = sqrt(sum((permute(xyz, [1 3 2]) - permute(xyz, [3 1 2])) .^ 2, 3));
    [~, nearest] = sort(D, 2);                           % each region's regions by distance
else
    warning('node_strength_RSN:xyz', ['The network table has no x_mni, y_mni, z_mni columns: ' ...
        'no comparison with compact region sets (z_compact, p_compact NaN)']);
end
assignments = string(nodes.Properties.VariableNames);
assignments = assignments(startsWith(assignments, 'rsn_') & ~endsWith(assignments, {'_code', '_fraction', '_coverage'}));
rows = {};
for assignment = assignments
    lab = network_labels(nodes.(assignment));            % blank, "other": no network, as in the figures
    nets = unique(lab(lab ~= "Other"), 'stable');
    for k = 1:size(M, 3)
        A = M(:, :, k);
        A(1:n + 1:end) = 0;
        strength = sum(A, 2);
        for nn = nets'
            m = find(lab == nn);
            q = numel(m);
            if q < 2, continue; end
            obs = sum(A(m, m), 'all') / (q * (q - 1));
            null = zeros(10000, 1);  nullc = null;
            for r = 1:10000
                p = randperm(rs, n, q);
                null(r) = sum(A(p, p), 'all') / (q * (q - 1));
                if has_xyz
                    c = nearest(randi(rs, n), 1:q);         % a compact set: a region and its q-1 nearest
                    nullc(r) = sum(A(c, c), 'all') / (q * (q - 1));
                else
                    nullc(r) = NaN;
                end
            end
            p_compact = NaN;                                % without centroids, not tested
            if has_xyz, p_compact = (1 + sum(nullc >= obs)) / 10001; end
            rows(end + 1, :) = {assignment, k, nn, q, obs, mean(strength(m)), ...
                (obs - mean(null)) / std(null), (1 + sum(null >= obs)) / 10001, ...
                (obs - mean(nullc)) / std(nullc), p_compact}; %#ok<AGROW>
        end
    end
end
if isempty(rows)
    warning('node_strength_RSN:networks', 'No network with 2 or more regions in the network table');
    return
end
P = cell2table(rows, 'VariableNames', {'assignment', 'state', 'network', 'n_nodes', 'within_mean', ...
    'node_strength_mean', 'z_within', 'p_within', 'z_compact', 'p_compact'});
P.q_within = nan(height(P), 1);  P.q_compact = P.q_within;
for a = unique(P.assignment)'
    m = P.assignment == a;
    P.q_within(m) = fdr_bh(P.p_within(m));
    P.q_compact(m) = fdr_bh(P.p_compact(m));
end
writetable(P, fullfile(out, ['RSN_profile_' tag '.csv']));
for assignment = setdiff(assignments, P.assignment', 'stable')
    fprintf('node_strength_RSN: no network of 2 or more regions in %s: left out\n', assignment);
end
if ~S.figures, return; end
fig_err = {};
for assignment = unique(P.assignment, 'stable')'      % the assignments with a network of 2+ regions
    try                                               % the table is written: a figure only
        plot_profile(P(P.assignment == assignment, :), has_xyz, S.alpha, assignment, tag, ...
            fullfile(out, sprintf('BNS_RSN_%s_%s.png', assignment, tag)));
    catch err
        fig_err{end + 1} = sprintf('%s: %s', assignment, err.message); %#ok<AGROW>
    end
end
if ~isempty(fig_err)
    error('node_strength_RSN:figure', 'BNS_RSN figure failed (%s)', strjoin(fig_err, '; '));
end
end

function plot_profile(Pa, has_xyz, alpha, assignment, tag, file)
% one panel per state: the z of every network, on the same axis in every
% panel; orange where q < alpha (FDR over the networks and states of the
% assignment), grey otherwise
if has_xyz, zc = 'z_compact'; qc = 'q_compact'; lab = 'compact random region sets';
else, zc = 'z_within'; qc = 'q_within'; lab = 'random region sets'; end
z = Pa.(zc)(isfinite(Pa.(zc)));
yl = [min([z; 0]), max([z; 0])];
yl = yl + [-0.08 0.08] * max(diff(yl), 1);
K = max(Pa.state);
fig = figure('Visible', 'off', 'Position', [100 100 max(300 * K, 520) 380], 'Color', 'w');
tl = tiledlayout(fig, 1, K, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:K
    ax = nexttile(tl);
    r = Pa(Pa.state == k, :);
    if isempty(r), axis(ax, 'off'); continue; end
    b = bar(ax, categorical(r.network, r.network), r.(zc), 'FaceColor', 'flat');
    b.CData = repmat([0.6 0.6 0.6], height(r), 1);
    sig = r.(qc) < alpha;
    b.CData(sig, :) = repmat([0.85 0.33 0.1], nnz(sig), 1);
    ylim(ax, yl);
    set(ax, 'TickLabelInterpreter', 'none', 'FontSize', 8);
    title(ax, sprintf('BNS %d', k), 'FontSize', 9);
end
ylabel(tl, ['z vs ' lab], 'FontSize', 9);
title(tl, {sprintf('%s, %s', strrep(tag, '_', ' '), assignment), ...
    'connectivity inside each network, in the mean of each BNS', ...
    sprintf('orange: q_FDR < %.2f, grey: not (FDR over the networks and BNS)', alpha)}, ...
    'FontSize', 9, 'Interpreter', 'none');
exportgraphics(fig, file);
close(fig);
end
