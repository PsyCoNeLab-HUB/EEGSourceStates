function [P, maps] = network_block_tests(C, nodes, G, opt)
%NETWORK_BLOCK_TESTS Which networks, and pairs of networks, each state strengthens or weakens.
%   [P, maps] = network_block_tests(C, nodes, G, opt)
%   C      edges x K x recordings: each recording's state contrast
%          (subject_state_contrasts; edges = lower triangle, as stage 3),
%          NaN where the recording has too few windows of the state
%   nodes  the network table rows of the regions (load_network_table);
%          every column rsn_* is an assignment of the regions to networks
%   G      atlas_regions (G.sphere for the spin test; may be empty)
%   opt    n_perm, n_boot, seed
%   For each state, every edge is tested over the recordings (one-sample t
%   of the contrasts: maps.t; maps.mean the mean contrast, maps.n the
%   recordings). A block is a network (edges inside it) or a pair of
%   networks (edges between them), "Other" left out (with a blank cell and
%   "other" in any case: network_labels, as the figures); its score is the mean
%   t of its edges. The score is compared with two nulls, two-sided:
%     random  the networks' labels shuffled over the regions (n_perm times):
%             is the block different from sets of regions of the same sizes?
%     spin    the labels rotated on the sphere (spin_permutations, n_perm
%             times): is it different from sets of regions with the same
%             sizes AND spatial layout? Neighbouring regions share signal
%             (source leakage) and change together, so a compact network
%             can pass the random null for that reason alone; the spin null
%             keeps this, and is the one to read. It is conservative for
%             a compact network shaped like a cap (visual cortex around
%             the occipital pole): rotations about an axis through it leave
%             it nearly in place, so its p cannot go far below 0.01.
%   z = (score - null mean) / null SD; p = share of the null at least as
%   far from the null mean; q = Benjamini-Hochberg over all blocks and
%   states of an assignment. Robustness: the recordings are resampled with
%   replacement n_boot times; boot_top = share of resamples in which the
%   block has the state's largest z (its strongest increase: the label that
%   would be given), boot_same_sign = share in which z keeps its sign.
%   For the label of a state, this is used rather than a mean + SD rule on
%   whole-brain node strength, which has no null, no unit of replication
%   and no control for spatial layout.
[nE, K, nRec] = size(C);
n = height(nodes);
if nE ~= n * (n - 1) / 2
    error('network_block_tests:size', '%d edges for %d regions', nE, n);
end
idx = find(tril(true(n), -1));
[mn, tv, nk] = edge_t(C);
maps = struct('mean', to_mat(mn, idx, n), 't', to_mat(tv, idx, n), 'n', nk);
rs = RandStream('mrg32k3a', 'Seed', opt.seed);
perm_rand = zeros(opt.n_perm, n);
for r = 1:opt.n_perm, perm_rand(r, :) = randperm(rs, n); end
perm_spin = spin_permutations(G, opt.n_perm, rs);
boot = randi(rs, nRec, opt.n_boot, nRec);      % resampled recordings, one row per resample
assignments = string(nodes.Properties.VariableNames);
assignments = assignments(startsWith(assignments, 'rsn_') & ~endsWith(assignments, {'_code', '_fraction', '_coverage'}));
T = maps.t;
T(isnan(T)) = 0;
P = table();
for a = assignments
    lab = network_labels(nodes.(a));                             % blank, "other": no network
    nets = unique(lab(lab ~= "Other"), 'stable');
    if numel(nets) < 1, continue; end
    [bi, bj] = find(triu(true(numel(nets))));
    E = double(lab == nets');
    score = block_scores(T, E, bi, bj);                          % blocks x K
    contrast = block_scores(fillz(maps.mean), E, bi, bj);
    [z_r, p_r, mu_r, sd_r] = null_compare(score, T, lab, nets, perm_rand, bi, bj);
    if isempty(perm_spin)
        z_s = nan(size(score)); p_s = z_s; mu = mu_r; sd = sd_r;
    else
        [z_s, p_s, mu, sd] = null_compare(score, T, lab, nets, perm_spin, bi, bj);
    end
    % bootstrap over recordings: which block has each state's largest z
    top = zeros(size(score));  same = zeros(size(score));
    for b = 1:opt.n_boot
        [~, tb] = edge_t(C(:, :, boot(b, :)));
        Tb = to_mat(tb, idx, n);
        Tb(isnan(Tb)) = 0;
        zb = (block_scores(Tb, E, bi, bj) - mu) ./ sd;
        [~, imax] = max(zb, [], 1);
        top(sub2ind(size(top), imax, 1:K)) = top(sub2ind(size(top), imax, 1:K)) + 1;
        same = same + (sign(zb) == sign((score - mu) ./ sd));
    end
    nb = numel(bi);
    kind = repmat("between", nb, 1);
    kind(bi == bj) = "within";
    q = sum(E, 1)';
    edges = q(bi) .* q(bj);                                       % edges between two networks
    edges(bi == bj) = q(bi(bi == bj)) .* (q(bi(bi == bj)) - 1) / 2;   % inside one
    for k = 1:K
        rows = table(repmat(a, nb, 1), repmat(k, nb, 1), nets(bi), nets(bj), kind, edges, ...
            repmat(nk(k), nb, 1), contrast(:, k), score(:, k), z_r(:, k), p_r(:, k), z_s(:, k), p_s(:, k), ...
            top(:, k) / opt.n_boot, same(:, k) / opt.n_boot, ...
            'VariableNames', {'assignment', 'state', 'network_a', 'network_b', 'type', 'n_edges', ...
            'n_recordings', 'mean_contrast', 'mean_t', 'z_random', 'p_random', 'z_spin', 'p_spin', ...
            'boot_top', 'boot_same_sign'});
        P = [P; rows]; %#ok<AGROW>
    end
end
if isempty(P), return; end
P.q_random = nan(height(P), 1);  P.q_spin = P.q_random;
for a = unique(P.assignment)'
    m = P.assignment == a;
    P.q_random(m) = fdr_bh(P.p_random(m));
    P.q_spin(m) = fdr_bh(P.p_spin(m));
end
P = movevars(P, 'q_random', 'After', 'p_random');
P = movevars(P, 'q_spin', 'After', 'p_spin');
end

function [mn, tv, nk] = edge_t(C)
% mean and one-sample t of each edge and state over the recordings that have the state
nk = squeeze(sum(~isnan(C(1, :, :)), 3));
nk = nk(:)';
mn = mean(C, 3, 'omitnan');
sd = std(C, 0, 3, 'omitnan');
tv = mn ./ (sd ./ sqrt(reshape(nk, 1, [])));
tv(:, nk < 3) = NaN;
end

function M = to_mat(v, idx, n)
K = size(v, 2);
M = zeros(n, n, K);
for k = 1:K
    A = zeros(n);
    A(idx) = v(:, k);
    M(:, :, k) = A + A';
end
end

function A = fillz(A)
A(isnan(A)) = 0;
end

function s = block_scores(T, E, bi, bj)
% mean of T over the edges of each block (T symmetric, zero diagonal)
n = size(T, 1);
cnt = E' * (1 - eye(n)) * E;
S = pagemtimes(pagemtimes(E', T), E) ./ cnt;
nn = size(E, 2);
lin = sub2ind([nn nn], bi, bj);
S = reshape(S, nn * nn, []);
s = S(lin, :);
end

function [z, p, mu, sd] = null_compare(score, T, lab, nets, perms, bi, bj)
nperm = size(perms, 1);
null = zeros([size(score), nperm]);
for r = 1:nperm
    Er = double(lab(perms(r, :)) == nets');
    null(:, :, r) = block_scores(T, Er, bi, bj);
end
mu = mean(null, 3);
sd = std(null, 0, 3);
z = (score - mu) ./ sd;
p = (1 + sum(abs(null - mu) >= abs(score - mu), 3)) / (nperm + 1);
end
