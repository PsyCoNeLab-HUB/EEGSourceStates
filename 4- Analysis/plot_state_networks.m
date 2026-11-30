function plot_state_networks(S, tag)
%PLOT_STATE_NETWORKS Figures of the states (BNS): connectograms and brain views.
%   plot_state_networks(S, tag) for the states of CAT_IC_dyn_<tag>.mat
%   (stage 3), in Analysis/Network visualization/<tag>/:
%     BNS_circular_<tag>.png    one column per state: top row, the
%       strongest 5% of the edges of the state's mean connectivity (the
%       maps of the BrainNet files, compute_export_nodes_edges); bottom row, the 5% of the
%       edges that differ most from the mean of all windows
%       (state_deviation_maps: red stronger, blue weaker in the state)
%     BNS_brain_<tag>.png       the same differences inside the cortex,
%       seen from the left, from above and from the right (one row per state)
%     BNS_brain_mean_<tag>.png  the same for the strongest 5% of the mean
%   Regions are coloured by network (the first of rsn_yeo7 or another rsn_*
%   column of S.network_table; network_colours: one colour per network).
%   The edges' width and darkness are on one scale for every panel of a
%   row of the connectograms, and for every panel of a brain figure (the
%   largest absolute weight drawn there): a state whose edges are weaker
%   looks weaker. The dots' sizes stay relative within each panel.
%   Under each figure (network_legend): every network's colour, abbreviation
%   and full name, what the edge colours and the dots' sizes mean, and under
%   the connectograms the key of the regions' labels. The state means share the
%   pattern common to all windows, so their strongest edges look alike in
%   every state; the differences show what is specific to each state.
%   Skipped with S.figures = false or without a network table; the brain
%   views also without the atlas geometry (atlas_regions).
if ~S.figures, return; end
R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results');
results = R.results;
nodes = load_network_table(S, results.roi_labels);
if isempty(nodes), return; end
cols = string(nodes.Properties.VariableNames);
cols = cols(startsWith(cols, 'rsn_') & ~endsWith(cols, {'_code', '_fraction', '_coverage'}));
if isempty(cols), fprintf('No rsn_* column in the network table: no state figures\n'); return; end
net = cols(1);
if any(cols == "rsn_yeo7"), net = "rsn_yeo7"; end
out = fullfile(analysis_dir(S), 'Network visualization', tag);
if ~isfolder(out), mkdir(out); end
M = results.mean_wpli_maps;
[D, ~, coverage] = state_deviation_maps(results);
K = size(M, 3);
frac = 0.05;
nets = unique(network_labels(nodes.(net)), 'stable');
ec = edge_colours();

% the edges drawn: per state, the strongest of the mean and the largest
% differences; one scale per row, so that the states compare
Tm = zeros(size(M));  Td = zeros(size(D));
for k = 1:K
    Tm(:, :, k) = top_edges(M(:, :, k), frac, 'positive');
    Td(:, :, k) = top_edges(D(:, :, k), frac, 'absolute');
end
fig = figure('Visible', 'off', 'Position', [50 50 330 * K 700], 'Color', 'w');
tl = tiledlayout(fig, 2, K, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:K
    ax = nexttile(tl, k);
    circular_graph(ax, Tm(:, :, k), nodes, net, 'weight', largest(Tm));
    title(ax, sprintf('BNS %d (%.0f%% of windows)', k, 100 * coverage(k)), 'FontSize', 9);
    ax = nexttile(tl, K + k);
    circular_graph(ax, Td(:, :, k), nodes, net, 'signed', largest(Td));
end
ylabel_tile(tl, 1, K, sprintf('Mean, strongest %g%%', 100 * frac));
ylabel_tile(tl, 2, K, sprintf('Difference from all windows, %g%%', 100 * frac));
title(tl, sprintf('%s: BNS', strrep(tag, '_', ' ')), 'FontSize', 11);
network_legend(fig, nets, {ec.weight, sprintf(['top row: the strongest %g%% of the edges of the ' ...
    'mean of the BNS (darker and wider: stronger; same scale in every panel of a row)'], 100 * frac); ...
    ec.positive, 'bottom row: stronger in the BNS than in all windows'; ...
    ec.negative, ['bottom row: weaker in the BNS than in all windows (wider: a larger difference; ' ...
    'same scale in every panel of a row)']}, nodes, ...
    ['Each half of a circle is one hemisphere; its regions are grouped by their own network ' ...
    'and ordered front to back, so mirrored positions need not hold the same region.']);
exportgraphics(fig, fullfile(out, ['BNS_circular_' tag '.png']), 'Resolution', 300);
close(fig);

G = atlas_regions(S, results.roi_labels, nodes);
if isempty(G.vertices), return; end
xyz = [nodes.x_mni, nodes.y_mni, nodes.z_mni];
[~, g] = ismember(network_labels(nodes.(net)), nets);
rgb = network_colours(nets);
rgb = rgb(g, :);
sets = {'', Td, 'signed', 'difference from all windows'; ...
        '_mean', Tm, 'weight', 'mean, strongest'};
views = {'left', 'top', 'right'};
names = {'left', 'top (L | R)', 'right'};               % as state_region_power (window_measures)
for s = 1:size(sets, 1)
    fig = figure('Visible', 'off', 'Position', [50 50 900 260 * K], 'Color', 'w');
    tl = tiledlayout(fig, K, 3, 'TileSpacing', 'none', 'Padding', 'compact');
    for k = 1:K
        for v = 1:3
            ax = nexttile(tl);
            glass_brain(ax, G, xyz, sets{s, 2}(:, :, k), rgb, views{v}, sets{s, 3}, largest(sets{s, 2}));
            if v == 1
                text(ax, 0, 1, sprintf('BNS %d (%.0f%%)', k, 100 * coverage(k)), 'Units', 'normalized', ...
                    'FontSize', 9, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
            end
            if k == 1, title(ax, names{v}, 'FontSize', 8, 'FontWeight', 'normal'); end
        end
    end
    title(tl, sprintf('%s: %s %g%% of edges', strrep(tag, '_', ' '), sets{s, 4}, 100 * frac), 'FontSize', 10);
    if strcmp(sets{s, 3}, 'signed')
        key = {ec.positive, 'stronger in the BNS than in all windows'; ...
            ec.negative, ['weaker in the BNS than in all windows (wider: a larger difference; same scale ' ...
            'in every panel)']};
    else
        key = {ec.weight, 'the mean of the BNS (darker and wider: stronger; same scale in every panel)'};
    end
    network_legend(fig, nets, key);
    exportgraphics(fig, fullfile(out, sprintf('BNS_brain%s_%s.png', sets{s, 1}, tag)), 'Resolution', 200);
    close(fig);
end
end

function ylabel_tile(tl, row, K, txt)
ax = nexttile(tl, (row - 1) * K + 1);
text(ax, -1.62, 0, txt, 'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', 9);
end

function m = largest(A)
% the largest absolute weight of the edges drawn (regions x regions x
% panels): the scale shared by those panels
m = max(abs(A(:)), [], 'omitnan');
end
