function St = k_stability(X, rec_windows, rec_group, NCs, method, opts, seed, n_splits, parallel, max_workers, progress)
%K_STABILITY Reproducibility of the states across halves of the recordings, for each number of states.
%   St = k_stability(X, rec_windows, rec_group, NCs, method, opts, seed, n_splits, parallel, max_workers, progress)
%   X            edges x windows, unit norm, the recordings one after the other
%   rec_windows  number of windows of each recording (in the order of X)
%   rec_group    group of each recording (the halves are stratified by group)
%   NCs          numbers of states
%   method       clustering_method; opts: reps, max_iterations, engine
%   For each of n_splits random halves of the recordings (stratified by
%   group; split b drawn from seed + b), each half is clustered with the
%   method at every number of states K (run_clustering_by_k, seeded
%   seed + 1000 b + K), every window of BOTH halves is labelled with each
%   half's maps by the method's similarity (the backfitting rule), and the
%   two labelings are compared by the adjusted Rand index (ARI: 1 when the
%   two halves give the same states, 0 at chance). The number of states is
%   then the largest whose states are as reproducible as the best (within
%   0.02 of the best median ARI: stage 3; merging two states consistently
%   is as reproducible as keeping them apart). When the best median ARI is
%   below 0.6, no number of states is stable: stage 3 then analyses the
%   most stable K, with a warning (the tolerance of 0.02 would take in most
%   K, and the largest would follow the range tested). The validity
%   criteria are not used for this: on real recordings the K they choose
%   can follow the range of K tested.
%   progress  true: a line after each split-half (split b of n, seconds
%           since the start), for long runs (default false)
%   St      table: K, stability (median ARI over the splits), ari_p10,
%           ari_p90; St.Properties.UserData: ari (splits x K), the halves
if nargin < 9, parallel = false; end
if nargin < 10, max_workers = 8; end
if nargin < 11, progress = false; end
t0 = tic;
rec_windows = rec_windows(:);
rec_group = rec_group(:);
n_rec = numel(rec_windows);
if n_rec < 2
    error('k_stability:recordings', 'The stability of the states needs at least 2 recordings');
end
stop = cumsum(rec_windows);
start = stop - rec_windows + 1;
nK = numel(NCs);
ari = nan(n_splits, nK);
halves = false(n_rec, n_splits);
for b = 1:n_splits
    rs = RandStream('mrg32k3a', 'Seed', seed + b);
    in1 = false(n_rec, 1);
    for g = unique(rec_group)'
        r = find(rec_group == g);
        r = r(randperm(rs, numel(r)));
        n1 = floor(numel(r) / 2) + (mod(numel(r), 2) == 1 && rand(rs) < 0.5);   % odd: the extra one to either half
        in1(r(1:n1)) = true;
    end
    if ~any(in1) || all(in1)                       % one recording in a single group: still two halves
        in1(:) = false;  in1(randi(rs, n_rec)) = true;
    end
    halves(:, b) = in1;
    w1 = windows_of(in1, start, stop);
    w2 = windows_of(~in1, start, stop);
    R1 = run_clustering_by_k(X(:, w1), NCs, method, opts, seed + 1000 * b, parallel, max_workers);
    R2 = run_clustering_by_k(X(:, w2), NCs, method, opts, seed + 1000 * b, parallel, max_workers);
    for i = 1:nK
        [~, l1] = max(state_similarity(R1.A_all{i}, X, method), [], 1);
        [~, l2] = max(state_similarity(R2.A_all{i}, X, method), [], 1);
        ari(b, i) = adjusted_rand(l1, l2);
    end
    if progress, fprintf('  split-half %d of %d (%.0f s)\n', b, n_splits, toc(t0)); end
end
St = table(NCs(:), median(ari, 1)', prctile(ari, 10, 1)', prctile(ari, 90, 1)', ...
    'VariableNames', {'K', 'stability', 'ari_p10', 'ari_p90'});
St.Properties.UserData = struct('ari', ari, 'halves', halves);
end

function w = windows_of(in, start, stop)
w = cell2mat(arrayfun(@(s) start(s):stop(s), find(in)', 'UniformOutput', false));
end

function a = adjusted_rand(x, y)
% adjusted Rand index of two labelings of the same windows
[~, ~, x] = unique(x(:));
[~, ~, y] = unique(y(:));
C = accumarray([x, y], 1);
pairs = @(v) sum(v .* (v - 1) / 2);
n = sum(C(:));
sr = pairs(sum(C, 2));  sc = pairs(sum(C, 1)');
expected = sr * sc / pairs(n);
top = (sr + sc) / 2;
if top == expected                                   % one cluster in both: identical
    a = double(isequal(x, y));
else
    a = (pairs(C(:)) - expected) / (top - expected);
end
end
