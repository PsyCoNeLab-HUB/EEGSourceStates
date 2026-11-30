function P = state_network_contrast(S, inv, band, tag)
%STATE_NETWORK_CONTRAST The networks each state strengthens or weakens, tested over recordings.
%   P = state_network_contrast(S, inv, band, tag) for the states of
%   CAT_IC_dyn_<tag>.mat (stage 3):
%   1. each recording's windows (stage 1, the measure the states were made
%      from) and state labels give its contrast per state: the mean of the
%      state's windows minus the mean of all its windows
%      (subject_state_contrasts; a state with fewer than
%      S.network_tests.min_windows windows is left out for that recording);
%   2. every network and pair of networks (each rsn_* column of
%      S.network_table, "Other" or blank left out) is scored by the mean t of its
%      edges, and compared with random labels and with labels rotated on
%      the sphere, which keep the spatial layout (spin test); the recordings
%      are resampled to show how stable each label is (network_block_tests;
%      S.network_tests.n_perm, n_boot).
%   Writes in Analysis/Network visualization/<tag>/:
%     state_network_contrast_<tag>.csv  one row per assignment, state and block
%     state_network_labels_<tag>.txt    per state, the blocks with q_spin < S.alpha
%                                       (q_random without a spin test)
%     state_contrast_<tag>.mat          the edge maps (mean contrast, t, recordings)
%     BNS_network_blocks_<assignment>_<tag>.png  z of every block and state
%                                       (grey: not tested, e.g. a state in too
%                                       few recordings, or inside a network
%                                       of one region)
%     state_contrasts_<tag>.mat         the recordings' contrasts (reused while
%                                       the stage 3 run and min_windows are the same)
%   The states were made from these windows, so the edge t values are
%   large by construction (k-means on noise alone gives large ones): only
%   the comparison of the blocks with random and rotated labels is a test,
%   of whether the edges that define a state gather in a network.
%   node_strength_RSN asks a different question: whether a network is
%   strongly connected in the state's mean connectivity, which is mostly
%   the pattern common to all states. This function asks what changes
%   when the brain is in the state, with the recordings as the units.
%   A figure that fails stops the function only once every table is
%   written, with the error state_network_contrast:figure (run_statistics
%   lists it as a figure failure).
check_state_outputs(S, tag);                         % the states of these settings and stage 1 outputs
R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results', 'run_id');
results = R.results;
P = table();
nodes = load_network_table(S, results.roi_labels);
if isempty(nodes), return; end
out = fullfile(analysis_dir(S), 'Network visualization', tag);
if ~isfolder(out), mkdir(out); end
opt = S.network_tests;
K = size(results.mean_wpli_maps, 3);
cache = fullfile(out, ['state_contrasts_' tag '.mat']);
C = [];
if isfile(cache)
    W = load(cache);
    if isequal(W.run_id, R.run_id) && isequal(W.min_windows, opt.min_windows), C = W.C; n_win = W.n_win; end
end
if isempty(C)
    [C, n_win] = recording_contrasts(S, inv, band, results, K, opt.min_windows);
    run_id = R.run_id;  min_windows = opt.min_windows; %#ok<NASGU>
    save(cache, 'C', 'n_win', 'run_id', 'min_windows', '-v7.3');
end
G = atlas_regions(S, results.roi_labels, nodes);
t0 = tic;
[P, maps] = network_block_tests(C, nodes, G, struct('n_perm', opt.n_perm, 'n_boot', opt.n_boot, 'seed', S.seed));
fprintf('State network contrasts: %d recordings, %d blocks, %d permutations (%s), %d resamples (%.0f s)\n', ...
    size(C, 3), height(P) / K, opt.n_perm, ternary(isempty(G.sphere), 'random only', 'random and spin'), ...
    opt.n_boot, toc(t0));
if isempty(P), return; end
writetable(P, fullfile(out, ['state_network_contrast_' tag '.csv']));
roi_labels = results.roi_labels; %#ok<NASGU>
save(fullfile(out, ['state_contrast_' tag '.mat']), 'maps', 'n_win', 'roi_labels');
write_labels(P, S.alpha, fullfile(out, ['state_network_labels_' tag '.txt']), ~isempty(G.sphere));
fig_err = {};
for a = unique(P.assignment)'
    try                                              % the tables are written: a figure only
        plot_blocks(P(P.assignment == a, :), S.alpha, ~isempty(G.sphere), ...
            fullfile(out, sprintf('BNS_network_blocks_%s_%s.png', a, tag)), S.figures, a, tag);
    catch err
        fig_err{end + 1} = sprintf('%s: %s', a, err.message); %#ok<AGROW>
    end
end
if ~isempty(fig_err)
    error('state_network_contrast:figure', 'BNS_network_blocks figure failed (%s)', strjoin(fig_err, '; '));
end
end

function [C, n_win] = recording_contrasts(S, inv, band, results, K, min_windows)
[subs, ~, ~, files] = stage1_outputs(S, inv, band);
if ~isequal(string(subs(:)), string(results.subjects(:)))
    error('state_network_contrast:recordings', ['The stage 1 outputs are not those of the stage 3 run ' ...
        '(recordings added or removed since): re-run stage 3']);
end
n = numel(results.roi_labels);
idx = find(tril(true(n), -1));
stop = cumsum(results.sub_trials);
start = stop - results.sub_trials + 1;
C = nan(numel(idx), K, numel(subs), 'single');
n_win = zeros(K, numel(subs));
fprintf('State contrasts of %d recordings: ', numel(subs));
for s = 1:numel(subs)
    W = load(files{s}, 'cmats');
    X = W.cmats{S.co};
    nw = size(X, 1);
    if nw ~= results.sub_trials(s)
        error('state_network_contrast:windows', '%s has %d windows, the stage 3 run %d: re-run stage 3', ...
            subs{s}, nw, results.sub_trials(s));
    end
    X = reshape(X, nw, n * n);
    [C(:, :, s), n_win(:, s)] = subject_state_contrasts(double(X(:, idx)), results.labels(start(s):stop(s)), K, min_windows);
    if mod(s, 20) == 0, fprintf('%d ', s); end
end
fprintf('done\n');
end

function write_labels(P, alpha, file, spin)
qcol = 'q_spin';  zcol = 'z_spin';  nul = 'labels rotated on the sphere (spin test)';
if ~spin, qcol = 'q_random'; zcol = 'z_random'; nul = 'random labels (no spin test: no sphere)'; end
fid = fopen(file, 'w');
fprintf(fid, ['Networks and pairs of networks whose connectivity changes in each state, tested over ' ...
    'recordings against %s; q < %.2f.\nboot_top: share of resampled sets of recordings in which the block ' ...
    'is the state''s strongest increase.\nThe states were made from these windows, so their edges differ ' ...
    'between states by construction: the edge t values (state_contrast_*.mat) are large even without states. ' ...
    'The test asks only whether the edges that define a state gather in a network more than labels ' ...
    'that keep the networks'' sizes (and, rotated, their layout) give.\n'], nul, alpha);
for a = unique(P.assignment)'
    fprintf(fid, '\n== %s\n', a);
    Pa = P(P.assignment == a, :);
    for k = unique(Pa.state)'
        r = Pa(Pa.state == k, :);
        r = sortrows(r, zcol, 'descend');
        fprintf(fid, 'State %d (%d recordings):\n', k, r.n_recordings(1));
        sig = r(r.(qcol) < alpha, :);
        if isempty(sig)
            [~, i] = max(abs(r.(zcol)));
            fprintf(fid, '  no block with q < %.2f; largest |z|: %s, z %.2f, q %.3f\n', alpha, ...
                block_name(r(i, :)), r.(zcol)(i), r.(qcol)(i));
        end
        for i = 1:height(sig)
            change = 'stronger';
            if sig.(zcol)(i) < 0, change = 'weaker'; end
            fprintf(fid, '  %-8s %-12s z %6.2f  q %.3f  mean contrast %+.4f  boot_top %.2f  same sign %.2f\n', change, ...
                block_name(sig(i, :)), sig.(zcol)(i), sig.(qcol)(i), sig.mean_contrast(i), sig.boot_top(i), sig.boot_same_sign(i));
        end
    end
end
fclose(fid);
end

function s = block_name(r)
if r.network_a == r.network_b, s = char(r.network_a); else, s = char(r.network_a + "-" + r.network_b); end
end

function plot_blocks(Pa, alpha, spin, file, figures, assignment, tag)
% z of every block in each state; a block without z (a state in fewer than
% 3 recordings, the inside of a network of one region) is drawn grey, not
% in the colour of a z, and a state without any z says "not tested"
if ~figures, return; end
zcol = 'z_spin'; qcol = 'q_spin'; lab = 'z against labels rotated on the sphere';
if ~spin, zcol = 'z_random'; qcol = 'q_random'; lab = 'z against random labels'; end
nets = unique([Pa.network_a; Pa.network_b], 'stable');
K = max(Pa.state);
lim = max(2, max(abs(Pa.(zcol))));
fig = figure('Visible', 'off', 'Position', [50 50 max(290 * K, 480) 350], 'Color', 'w');
tl = tiledlayout(fig, 1, K, 'TileSpacing', 'compact');
for k = 1:K
    ax = nexttile(tl);
    Z = nan(numel(nets));  Q = Z;
    r = Pa(Pa.state == k, :);
    [~, i] = ismember(r.network_a, nets);  [~, j] = ismember(r.network_b, nets);
    Z(sub2ind(size(Z), i, j)) = r.(zcol);  Z(sub2ind(size(Z), j, i)) = r.(zcol);
    Q(sub2ind(size(Q), i, j)) = r.(qcol);  Q(sub2ind(size(Q), j, i)) = r.(qcol);
    h = imagesc(ax, Z, [-lim lim]);
    h.AlphaData = ~isnan(Z);                         % NaN: transparent, on the grey axes
    set(ax, 'Color', [0.8 0.8 0.8]);
    colormap(ax, diverging());
    [y, x] = find(Q < alpha);
    hold(ax, 'on');
    plot(ax, x, y, 'k*', 'MarkerSize', 5);
    set(ax, 'XTick', 1:numel(nets), 'XTickLabel', nets, 'YTick', 1:numel(nets), 'YTickLabel', nets, ...
        'FontSize', 7, 'XTickLabelRotation', 90, 'TickLabelInterpreter', 'none');
    axis(ax, 'square');
    if all(isnan(Z(:)))
        text(ax, (numel(nets) + 1) / 2, (numel(nets) + 1) / 2, sprintf('not tested\n(in %d recordings)', ...
            max([0; r.n_recordings])), 'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    title(ax, sprintf('BNS %d', k), 'FontSize', 9);
end
cb = colorbar(ax);
cb.Label.String = lab;
title(tl, {sprintf('%s, %s', strrep(tag, '_', ' '), assignment), 'change in each BNS, by network', ...
    sprintf('* q < %.2f; grey: not tested', alpha)}, 'FontSize', 10, 'Interpreter', 'none');
exportgraphics(fig, file, 'Resolution', 200);
close(fig);
end

function c = diverging()
% blue - white - red
t = linspace(0, 1, 128)';
c = [[0.13 + 0.87 * t, 0.40 + 0.60 * t, 0.75 + 0.25 * t]; [ones(128, 1), 1 - 0.85 * t, 1 - 0.85 * t]];
c(129:end, 1) = 1 - 0.2 * t;
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
