function tests = test_stage3
%TEST_STAGE3 Tests of stage 3 (brain network states and their features).
%   From the pipeline folder:  results = runtests('tests');  table(results)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.S = setup_toolboxes(dev_settings());
end

function maps = random_maps(n, K, seed)
rng(seed);
low = find(tril(true(n), -1));
maps = zeros(n, n, K);
for k = 1:K
    M = zeros(n);  M(low) = randn(numel(low), 1);  maps(:, :, k) = M + M';
end
end

function X = windows_of(maps, lab, noise)
X = zeros(size(maps, 1), size(maps, 1), numel(lab));
for t = 1:numel(lab)
    X(:, :, t) = maps(:, :, lab(t)) + noise * randn(size(maps, 1));
end
end

function test_smoothing_rejects_short_segments_between_neighbours(tc)
% a 2-window segment of state 3 between states 1 and 2; a 1-window segment
% with minTime = 1
maps = random_maps(6, 3, 3);
lab = [1 1 1 1 3 3 2 2 2 2];
X = windows_of(maps, lab, 0.01);
L = MicroSmoothConn({X}, maps, 'reject segments', struct('minTime', 2), 1);
verifyTrue(tc, all(ismember(L{1}(5:6), [1 2])));
verifyFalse(tc, any(L{1} == 3));
L = MicroSmoothConn({X}, maps, 'reject segments', struct('minTime', 1), 1);
verifyEqual(tc, L{1}, lab);                               % nothing shorter than 2: unchanged
% minTime = 1 rejects segments of one window: smoothed labels differ from
% the raw ones as soon as there is one, so both label sets are tested
lab1 = [1 1 1 3 2 2 2 2];
L = MicroSmoothConn({windows_of(maps, lab1, 0.01)}, maps, 'reject segments', struct('minTime', 1), 1);
verifyFalse(tc, any(L{1} == 3));
verifyEqual(tc, L{1}([1:3, 5:8]), lab1([1:3, 5:8]));
% with a cut after window 5 the short run of state 3 is split: each part is
% the edge of its piece and is smoothed within the piece only
L = MicroSmoothConn({X}, maps, 'reject segments', struct('minTime', 1, 'pieces', {{[1 1 1 1 1 2 2 2 2 2]}}), 1);
verifyEqual(tc, L{1}([5 6]), [1 2]);
end

function test_smoothing_does_not_depend_on_scan_direction(tc)
% Rejecting short segments of the reversed recording gives the
% reversed labels (a left-to-right rule changes 30-43%); no
% segment of 1 .. minTime windows is left, and smoothing never adds a state
maps = random_maps(8, 4, 21);
rng(22);
lab = zeros(1, 0);
while numel(lab) < 600                                   % segments of 1 .. 7 windows
    lab = [lab, repmat(randi(4), 1, randi(7))]; %#ok<AGROW>
end
X = windows_of(maps, lab, 2);                            % noisy: many short runs
raw = MicroSmoothConn({X}, maps, 'reject segments', struct('minTime', 0), 1);
for m = [1 2 3 5]
    f = MicroSmoothConn({X}, maps, 'reject segments', struct('minTime', m), 1);
    b = MicroSmoothConn({flip(X, 3)}, maps, 'reject segments', struct('minTime', m), 1);
    verifyEqual(tc, flip(b{1}), f{1});
    len = diff([0, find(diff(f{1}) ~= 0), numel(f{1})]);
    verifyGreaterThan(tc, min(len), m);
    verifyTrue(tc, all(ismember(f{1}, raw{1})));
end
% two adjacent 1-window segments (states 2 and 3 between runs of state 1):
% removing the cheaper one first (window 4 joins state 3, losing 0.1) gives
% 1 1 1 3 3 1 1 1 in both directions; a left-to-right rule gives
% 1 1 1 2 2 1 1 1 on the reversed recording
Sim = [repmat([1 0 0], 3, 1); 0 1 0.9; 0 0.5 1; repmat([1 0 0], 3, 1)];
fwd = smooth_sim(Sim, 1);
bwd = smooth_sim(flipud(Sim), 1);
verifyEqual(tc, fwd, [1 1 1 3 3 1 1 1]);
verifyEqual(tc, flip(bwd), fwd);
end

function L = smooth_sim(Sim, m)
% MicroSmoothConn on windows whose similarities to K maps are exactly Sim
% (n x K): orthonormal maps, each window the mixture Sim(t, :) of the maps
n = 6;  K = size(Sim, 2);
low = find(tril(true(n), -1));
Q = orth(randn(numel(low), K));
M = zeros(n, n, K);  X = zeros(n, n, size(Sim, 1));
for k = 1:K, T = zeros(n); T(low) = Q(:, k); M(:, :, k) = T + T'; end
for t = 1:size(Sim, 1)
    T = zeros(n); T(low) = Q * Sim(t, :)'; X(:, :, t) = T + T';
end
o = struct('minTime', m, 'method', struct('name', 'dot', 'similarity', @(A, D) A' * D, 'polarity', 'signed'));
L = MicroSmoothConn({X}, M, 'reject segments', o, 1);
L = L{1};
end

function test_backfitting_gives_the_clustering_labels(tc)
% windows clustered by modkmeans as in stage 3 (uncentred, unit norm); the
% backfitting of the same windows on the same maps gives the same labels
rng(12);
n = 10;  maps = abs(random_maps(n, 3, 12));
lab = repmat([1 1 2 2 2 3 3], 1, 20);
W = abs(windows_of(maps, lab, 0.3));
low = find(tril(true(n), -1));
X = reshape(W, n * n, []);  X = X(low, :);  X = X ./ vecnorm(X, 2, 1);
rng(13, 'twister');
[A, L] = modkmeans(X, 3, struct('reps', 10, 'optimised', 1, 'verbose', 0));
M = zeros(n, n, 3);
for k = 1:3, T = zeros(n); T(low) = A(:, k); M(:, :, k) = T + T'; end
f = [tempname '.mat'];
cmats = {[], permute(W, [3 1 2])}; %#ok<NASGU>
save(f, 'cmats');
[~, ~, ind] = do_backfitting(struct('cCAT', 3, 'states_maps_all', M, 'conn', 2), {f}, 1);
delete(f);
verifyEqual(tc, ind{1}(:), L(:));
end

function test_microfeatures_known_sequence(tc)
% labels 1 1 | 2 2 2 | 1 | 2 2 | 1 1 1: complete segments are 2 2 2, 1, 2 2
lab = [1 1 2 2 2 1 2 2 1 1 1];
n = 5;  W = rand(n, n, numel(lab));  maps = rand(n, n, 2);
R = extract_microfeatures(struct('cCAT', 2, 'deltat', 0.5), {lab}, maps, {W}, 1);
verifyEqual(tc, R.MeanDuration{1}, [0.5, 1.25], 'AbsTol', 1e-12);     % seconds
verifyEqual(tc, R.Coverage{1}, 100 * [6, 5] / 11, 'AbsTol', 1e-12);
verifyEqual(tc, R.MeanOccurrence{1}, [1, 2] / 3, 'AbsTol', 1e-12);    % per second of complete segments
verifyEqual(tc, R.OrgTM{1}, 100 * [0 2; 2 0] / 4, 'AbsTol', 1e-12);
% a cut between windows 6 and 7: the segments "1" and "2 2" become edges
R = extract_microfeatures(struct('cCAT', 2, 'deltat', 0.5, 'pieces', {{[1 1 1 1 1 1 2 2 2 2 2]}}), {lab}, maps, {W}, 1);
verifyEqual(tc, R.MeanDuration{1}, [NaN, 1.5], 'AbsTol', 1e-12);
verifyEqual(tc, sum(R.OrgTM{1}(:)), 100, 'AbsTol', 1e-12);
verifyEqual(tc, R.OrgTM{1}, 100 * [0 1; 2 0] / 3, 'AbsTol', 1e-12);   % no transition across the cut
end

function test_microstates_parameters(tc)
lab = [1 1 2 2 2 1 2 2 1 1 1];
n = 5;  W = rand(n, n, numel(lab));
corr_tw = {rand(2, numel(lab))};
R = extract_microstates(struct('cCAT', 2, 'deltat', 0.5), corr_tw, {lab}, {W}, 1);
verifyEqual(tc, R.fraction_covtime{1}, 6 / 11, 'AbsTol', 1e-12);
verifyEqual(tc, R.freq_occurence{2}, 2 / 5.5, 'AbsTol', 1e-12);       % 2 segments in 5.5 s
verifyEqual(tc, R.avg_lifespan{1}, mean([2 1 3]) * 0.5, 'AbsTol', 1e-12);
verifyEqual(tc, sum(R.TR{1}, 2), [1; 1], 'AbsTol', 1e-12);
verifyLessThan(tc, R.GEV{1} + R.GEV{2}, 1 + 1e-12);
R = extract_microstates(struct('cCAT', 3, 'deltat', 0.5), {rand(3, numel(lab))}, {lab}, {W}, 1);
verifyTrue(tc, isnan(R.avg_lifespan{3}) && R.fraction_covtime{3} == 0);   % never visited: NaN lifespan, not 0
verifyTrue(tc, all(isnan(R.TR{1}(3, :))));
end

function test_explained_variance_uses_the_clustering_similarity(tc)
% Windows equal to (scaled) state maps are explained entirely, in
% the clustering's own geometry; a state never visited explains 0; both
% feature functions give the same GEV; MeanDurationAll is NaN without a
% complete segment (not 0)
n = 6;  maps = abs(random_maps(n, 3, 51)) + 0.5;           % positive, like wPLI
lab = [1 1 2 2 2 1 1 2 2 1 1];
W = maps(:, :, lab) .* reshape(1 + rand(1, numel(lab)), 1, 1, []);
low = find(tril(true(n), -1));
M = reshape(maps, n * n, []);  M = M(low, :);
X = reshape(W, n * n, []);  X = X(low, :);
for name = {'modkmeans', 'kmeans_correlation'}
    method = clustering_method(name{1});
    g = explained_variance(M, X, lab, method);
    verifyEqual(tc, sum(g), 1, 'AbsTol', 1e-12);
    verifyEqual(tc, g(3), 0);
    R = extract_microfeatures(struct('cCAT', 3, 'deltat', 0.5, 'method', method), {lab}, maps, {W}, 1);
    P = extract_microstates(struct('cCAT', 3, 'deltat', 0.5, 'method', method, 'state_maps', maps), ...
        {rand(3, numel(lab))}, {lab}, {W}, 1);
    verifyEqual(tc, [P.GEV{:}], R.IndGEV{1}, 'AbsTol', 1e-12);
    verifyEqual(tc, R.TotalExpVar{1}, 1, 'AbsTol', 1e-12);
end
% noisy windows: the uncentred cosine of modkmeans explains more than the
% centred correlation would (the common level)
Xn = X + 0.3 * randn(size(X));
gm = explained_variance(M, Xn, lab, clustering_method('modkmeans'));
gc = explained_variance(M, Xn, lab, clustering_method('kmeans_correlation'));
verifyGreaterThan(tc, sum(gm), sum(gc));
R = extract_microfeatures(struct('cCAT', 2, 'deltat', 0.5), {[1 1 1 2 2 2]}, maps(:, :, 1:2), {W(:, :, 1:6)}, 1);
verifyTrue(tc, isnan(R.MeanDurationAll{1}));               % only the two edge segments
end

function test_stability_chooses_planted_k(tc)
% 3 planted states in 8 recordings of 2 groups: the states found in two
% halves of the recordings agree best (ARI near 1) at k = 3
n = 10;  maps = abs(random_maps(n, 3, 61)) + 0.2;
low = find(tril(true(n), -1));
X = [];  rec_windows = zeros(8, 1);
rng(62);
for r = 1:8
    lab = repelem(randi(3, 1, 30), randi([3 8], 1, 30));          % runs of 3-8 windows
    W = windows_of(maps, lab, 0.15);
    W = reshape(W, n * n, []);
    X = [X, W(low, :)]; %#ok<AGROW>
    rec_windows(r) = numel(lab);
end
X = X ./ vecnorm(X, 2, 1);
method = clustering_method('modkmeans');
o = struct('reps', 5, 'max_iterations', 200, 'engine', 'fast');
St = k_stability(X, rec_windows, [1 1 1 1 2 2 2 2], 2:5, method, o, 1, 5);
verifyEqual(tc, St.K', 2:5);
best = max(St.stability);
i = find(St.stability >= best - 0.02, 1, 'last');          % stage 3's rule
verifyEqual(tc, St.K(i), 3);
verifyGreaterThan(tc, St.stability(St.K == 3), 0.9);
verifyLessThan(tc, St.stability(St.K == 4), 0.9);          % a planted state split in two: not reproducible
H = St.Properties.UserData.halves;                          % stratified: 2 of each group in each half
verifyEqual(tc, sum(H(1:4, :)), 2 * ones(1, 5));
verifyEqual(tc, sum(H(5:8, :)), 2 * ones(1, 5));
end

function test_continuum_test_tells_clusters_from_a_continuum(tc)
% 3 planted states: the gain of k = 3 over one state exceeds every null of
% both kinds and the windows are bimodal between the maps; one Gaussian
% cloud around a mean pattern: the gain is that of the nulls
S = tc.TestData.S;
S.parallel = false;
S.continuum_test = struct('n_null', 4, 'nulls', {{'recording', 'pooled'}}, 'n_windows', 1200, 'reps', 5, ...
    'splits', 4, 'stab_reps', 3);
cfg = struct('NCs', 2:4, 'max_iterations', 200, 'engine', 'fast');
method = clustering_method('modkmeans');
n = 10;  low = find(tril(true(n), -1));
maps = abs(random_maps(n, 3, 71)) + 0.2;
rng(72);
W = [];  nw = zeros(12, 1);
for r = 1:12
    lab = repelem(randi(3, 1, 25), randi([3 6], 1, 25));
    X = reshape(windows_of(maps, lab, 0.15), n * n, []);
    W = [W; X(low, :)']; %#ok<AGROW>
    nw(r) = numel(lab);
end
grp = repelem([1; 2], 6);
T = continuum_test(S, method, cfg, W, nw, grp, 3);
verifyEqual(tc, unique(T.null), ["pooled"; "recording"]);
g = T(T.k == 3 & T.measure == "gain", :);
verifyEqual(tc, g.p, [0.2; 0.2]);                    % above all 4 nulls of each kind
verifyGreaterThan(tc, g.real, g.null_max);
b = T(T.measure == "bimodality", :);
verifyGreaterThan(tc, b.real, b.null_max);
verifyEqual(tc, b.k, [3; 3]);
% K = [] (S.k_rule = 'null_excess'): the bimodality at every k, the other
% rows and the bimodality at k = 3 as with K = 3 (the same nulls)
T0 = continuum_test(S, method, cfg, W, nw, grp, []);
verifyEqual(tc, unique(T0.k(T0.measure == "bimodality"))', 2:4);
verifyEqual(tc, T0(T0.measure ~= "bimodality" | T0.k == 3, :), T);
Wc = mean(W, 1) + randn(size(W, 1), 3) * (0.1 * randn(3, numel(low))) + 0.05 * randn(size(W));
Tc = continuum_test(S, method, cfg, Wc, nw, grp, 3);
gc = Tc(Tc.k == 3 & Tc.measure == "gain", :);
verifyLessThan(tc, abs(gc.real - gc.null_mean) ./ gc.null_sd, 3);
verifyLessThan(tc, gc.real, max(g.null_max) + 0.05);
end

function test_continuum_test_with_values_near_zero(tc)
% two recordings with connectivity near 0 and two far above (wPLI): the
% recording null stays within each edge's range, so no window of it has an
% edge at exactly 0 (modkmeans scales its first maps edge by edge: 0 / 0 for
% one state; with values below 0 set to 0 this would stop with an error).
% The last recording has fewer windows than its share of the sample: the
% log gives the windows drawn per recording
S = tc.TestData.S;
S.parallel = false;
S.continuum_test = struct('n_null', 2, 'nulls', {{'recording'}}, 'n_windows', 400, 'reps', 2, ...
    'splits', 2, 'stab_reps', 1);
cfg = struct('NCs', 2:3, 'max_iterations', 100, 'engine', 'fast');
rng(73);
W = [0.01 + 0.005 * abs(randn(200, 15)); abs(0.3 + 0.15 * randn(140, 15)) + 1e-4];   % 100, 100, 100, 40 windows, 15 edges
method = clustering_method('modkmeans');
txt = evalc('T = continuum_test(S, method, cfg, W, [100; 100; 100; 40], [1; 1; 2; 2], 3);');
verifyTrue(tc, all(isfinite(T.null_mean)));
verifySubstring(tc, txt, 'Continuum test: 340 windows (40 to 100, median 100 per recording)');
end

function test_criteria_choose_planted_k(tc)
% the criteria function (KL_nrm, CV and 8 CVIK indices, meta-criterion)
rng(4);
p = 200;  K = 4;  n = 2000;
P = randn(p, K);
lab = repmat(1:K, 1, n / K);
X = P(:, lab) + 0.8 * randn(p, n);
X = X - mean(X, 1);  X = X ./ vecnorm(X, 2, 1);
rng(5, 'twister');
[~, ~, Res] = modkmeans(X, 3:7, struct('reps', 10, 'optimised', 1, 'verbose', 0));
E = calc_criteria_ignoring_no_members(X, Res.A_all, Res.L_all, 3:7);
verifyEqual(tc, E.optClu, K);
verifyEqual(tc, height(E.table), 5);
verifyEqual(tc, numel(E.critList), 10);
end

function test_fast_modkmeans_equals_toolbox(tc)
% modkmeans_fast gives modkmeans' labels, maps and fit from the same seed,
% on uncentred positive windows (as stage 3) and on centred ones; the
% engine choice gives the same result serial or through run_clustering_by_k
rng(8);
p = 120;  n = 1500;
P = rand(p, 4);
lab = randi(4, 1, n);
Xpos = abs(P(:, lab) + 0.6 * randn(p, n));
Xc = Xpos - mean(Xpos, 1);
for X = {Xpos ./ vecnorm(Xpos, 2, 1), Xc ./ vecnorm(Xc, 2, 1)}
    for K = [3 5]
        opts = struct('reps', 6, 'optimised', 1, 'verbose', 0, 'max_iterations', 1000);
        rng(30 + K, 'twister');
        [~, ~, R0] = modkmeans(X{1}, K, opts);
        rng(30 + K, 'twister');
        R1 = modkmeans_fast(X{1}, K, opts);
        verifyEqual(tc, R1.L_all{1}, R0.L_all{1});
        verifyEqual(tc, R1.A_all{1}, R0.A_all{1}, 'AbsTol', 1e-10);
        verifyEqual(tc, R1.Z_all{1}, R0.Z_all{1}, 'AbsTol', 1e-10);
        verifyEqual(tc, [R1.sig2_modk R1.sig2_modk_mcv R1.R2 R1.MSE], ...
            [R0.sig2_modk R0.sig2_modk_mcv R0.R2 R0.MSE], 'RelTol', 1e-9);
    end
end
cfg = struct('reps', 4, 'max_iterations', 1000);
Rf = run_clustering_by_k(X{1}, 3:4, clustering_method('modkmeans', 'fast'), setfield(cfg, 'engine', 'fast'), 7, false); %#ok<SFLD>
Rt = run_clustering_by_k(X{1}, 3:4, clustering_method('modkmeans', 'toolbox'), setfield(cfg, 'engine', 'toolbox'), 7, false); %#ok<SFLD>
verifyEqual(tc, Rf.L_all, Rt.L_all);
verifyError(tc, @() modkmeans_fast(X{1}, 3, struct('b', 2, 'optimised', 1)), 'modkmeans_fast:options');
end

function test_kmeans_correlation_method(tc)
% the alternative clustering (S.clustering = 'kmeans_correlation'): states
% that differ by the sign of their pattern around the window mean are
% found; the method's similarity is the correlation; backfitting with it
% gives the clustering labels; run_clustering_by_k seeds each K
rng(21);
n = 12;  low = find(tril(true(n), -1));  p = numel(low);
P = randn(p, 1);  P = P - mean(P);  Q = randn(p, 1);  Q = Q - mean(Q);
pats = [P, -P, Q];
lab = repmat([1 1 1 2 2 3 3 3 3], 1, 30);
X = 0.5 + 0.1 * pats(:, lab) + 0.05 * randn(p, numel(lab));     % positive, like wPLI windows
X = X ./ vecnorm(X, 2, 1);
M = clustering_method('kmeans_correlation');
opts = struct('reps', 10, 'max_iterations', 200);
rng(5, 'twister');
R = M.fit(X, 3, opts);
L = R.L_all{1};
C = accumarray([lab(:), L(:)], 1);
verifyEqual(tc, sort(max(C, [], 2)), sort(accumarray(lab(:), 1)));   % each planted state in one cluster
verifyEqual(tc, numel(unique(L)), 3);
verifyEqual(tc, R.Z_all{1}(:, 1:5), corr(R.A_all{1}, X(:, 1:5)), 'AbsTol', 1e-10);
verifyEqual(tc, state_similarity(R.A_all{1}, X(:, 1:5), M), corr(R.A_all{1}, X(:, 1:5)), 'AbsTol', 1e-10);
W = zeros(n, n, numel(lab));  Mm = zeros(n, n, 3);
for t = 1:numel(lab), T = zeros(n); T(low) = X(:, t); W(:, :, t) = T + T'; end
for k = 1:3, T = zeros(n); T(low) = R.A_all{1}(:, k); Mm(:, :, k) = T + T'; end
f = [tempname '.mat'];
cmats = {[], permute(W, [3 1 2])}; %#ok<NASGU>
save(f, 'cmats');
[~, ~, ind] = do_backfitting(struct('cCAT', 3, 'states_maps_all', Mm, 'conn', 2, 'method', M), {f}, 1);
sm = MicroSmoothConn({W}, Mm, 'reject segments', struct('minTime', 0, 'method', M), 1);
delete(f);
verifyEqual(tc, ind{1}(:), L(:));
verifyEqual(tc, sm{1}(:), L(:));                                      % no smoothing: the same labels
rng(11, 'twister');  g = rng;
Res = run_clustering_by_k(X, 3:4, M, opts, 2, false);
verifyEqual(tc, rng, g);                                              % the caller's generator restored
rng(2 + 3, 'twister');
R3 = M.fit(X, 3, opts);
verifyEqual(tc, Res.L_all{1}, R3.L_all{1});
verifyEqual(tc, Res.method, 'kmeans_correlation');
verifyError(tc, @() clustering_method('no_such_method'), 'clustering_method:unknown');
end

function test_clustering_cache_keys_accept_listed_earlier_code(tc)
% a change of fun/Clustering makes the cached clusterings stale, unless
% fun/Clustering/equivalent_code.txt lists another code as clustering
% the same (a change of comments, for instance); without the list, the key
% of a clustering depends on its settings and the current code only
S = tc.TestData.S;
tmp = tempname;  mkdir(tmp);  cleanup = onCleanup(@() rmdir(tmp, 's')); %#ok<NASGU>
dst = fullfile(tmp, '3- Dynamic connectivity', 'fun', 'Clustering');
mkdir(dst);
copyfile(fullfile(S.root, '3- Dynamic connectivity', 'fun', 'Clustering', '*.m'), dst);
mkdir(fullfile(tmp, '3- Dynamic connectivity', 'fun', 'ICA'));       % also in the clustering's code
copyfile(fullfile(S.root, '3- Dynamic connectivity', 'fun', 'ICA', 'load_and_concatenate.m'), ...
    fullfile(tmp, '3- Dynamic connectivity', 'fun', 'ICA'));
S.root = tmp;
K = struct('ids', {{'a', 'b'}}, 'windows', [10 12], 'stage1', {{'k1:i1', 'k2:i2'}}, ...
    'cfg', struct('NCs', 3:7, 'reps', 20), 'seed', 1, 'method', 'modkmeans');
[keys, old_code] = clustering_cache_keys(S, K);
K0 = K;  K0.code = code_fingerprint(S, 'clustering');
verifyEqual(tc, keys, {hash_text(jsonencode(K0))});                   % no list: the current key only
fid = fopen(fullfile(dst, 'clustering_method.m'), 'a');
fprintf(fid, '\n%% a change of the clustering code\n');
fclose(fid);
[keys2, code] = clustering_cache_keys(S, K);
verifyNotEqual(tc, keys2{1}, keys{1});
verifyEqual(tc, numel(keys2), 1);                                     % not listed: stale
writelines(["% comment " + code + " " + old_code, code + " " + old_code + " a note", ...
    "0123456789abcdef " + old_code + " another current code"], fullfile(dst, 'equivalent_code.txt'));
verifyEqual(tc, clustering_cache_keys(S, K), {keys2{1}, keys{1}});    % listed: the other key accepted
K.seed = 2;                                                           % other settings: other keys
verifyEmpty(tc, intersect(clustering_cache_keys(S, K), [keys, keys2]));
end

function test_fast_kmeans_equals_matlab_kmeans(tc)
% the batch k-means of cluster_kmeans_correlation ('fast') gives the labels
% of MATLAB's kmeans (correlation distance, batch phase) from the same
% starting windows, over several iterations; with k-means++ starts and
% restarts both find the planted partition with the same total distance
rng(31);
p = 80;  n = 900;  K = 4;
P = randn(p, K);
lab = randi(K, 1, n);
X = 0.4 + 0.1 * P(:, lab) + 0.12 * randn(p, n);
opts = struct('reps', 1, 'max_iterations', 100, 'engine', 'fast');
for trial = 1:3
    start = randperm(n, K);
    R = cluster_kmeans_correlation(X, K, setfield(opts, 'start', start)); %#ok<SFLD>
    idx = kmeans(X', K, 'Distance', 'correlation', 'Start', X(:, start)', 'OnlinePhase', 'off', 'MaxIter', 100);
    verifyEqual(tc, R.L_all{1}, idx(:)');
end
opts = struct('reps', 10, 'max_iterations', 100);
rng(1, 'twister');  Rf = cluster_kmeans_correlation(X, K, setfield(opts, 'engine', 'fast')); %#ok<SFLD>
rng(1, 'twister');  Rt = cluster_kmeans_correlation(X, K, setfield(opts, 'engine', 'toolbox')); %#ok<SFLD>
C = accumarray([Rf.L_all{1}(:), Rt.L_all{1}(:)], 1);
verifyEqual(tc, nnz(C), K);                                      % the same partition
verifyEqual(tc, sort(max(accumarray([lab(:), Rf.L_all{1}(:)], 1), [], 2)), sort(accumarray(lab(:), 1)));
verifyEqual(tc, Rf.R2, Rt.R2, 'RelTol', 1e-9);
end

function test_fast_kmeans_refills_an_empty_state_as_matlab(tc)
% a state left without windows (here: two equal starting windows, so the
% second has none) restarts from the window farthest from its state's new
% centroid, which leaves its state, as kmeans' 'EmptyAction' 'singleton':
% the same labels as MATLAB's kmeans from the same starts
rng(32);
p = 60;  n = 600;  K = 4;
P = randn(p, K);
lab = randi(K, 1, n);
X = 0.4 + 0.1 * P(:, lab) + 0.15 * randn(p, n);
opts = struct('reps', 1, 'max_iterations', 100, 'engine', 'fast');
for trial = 1:3
    s = randperm(n, K - 1);
    start = [s(1), s];                           % states 1 and 2 start equal: 2 is empty
    R = cluster_kmeans_correlation(X, K, setfield(opts, 'start', start)); %#ok<SFLD>
    idx = kmeans(X', K, 'Distance', 'correlation', 'Start', X(:, start)', 'OnlinePhase', 'off', ...
        'MaxIter', 100, 'EmptyAction', 'singleton');
    verifyEqual(tc, R.L_all{1}, idx(:)');
    verifyEqual(tc, numel(unique(R.L_all{1})), K);
end
end

function test_clustering_equivalence_rows_for_some_methods(tc)
% a row of equivalent_code.txt whose note starts with methods and a colon
% applies only to clusterings of those methods
S = tc.TestData.S;
tmp = tempname;  mkdir(tmp);  cleanup = onCleanup(@() rmdir(tmp, 's')); %#ok<NASGU>
dst = fullfile(tmp, '3- Dynamic connectivity', 'fun', 'Clustering');
mkdir(dst);
copyfile(fullfile(S.root, '3- Dynamic connectivity', 'fun', 'Clustering', '*.m'), dst);
mkdir(fullfile(tmp, '3- Dynamic connectivity', 'fun', 'ICA'));       % also in the clustering's code
copyfile(fullfile(S.root, '3- Dynamic connectivity', 'fun', 'ICA', 'load_and_concatenate.m'), ...
    fullfile(tmp, '3- Dynamic connectivity', 'fun', 'ICA'));
S.root = tmp;
K = struct('ids', {{'a'}}, 'windows', 10, 'stage1', {{'k1:i1'}}, 'cfg', struct('NCs', 3:5), 'seed', 1, ...
    'method', 'modkmeans');
[~, code] = clustering_cache_keys(S, K);
writelines([code + " 0123456789abcdef0123456789abcdef modkmeans: a note", ...
    code + " fedcba9876543210fedcba9876543210 modkmeans,kmeans_correlation: another"], ...
    fullfile(dst, 'equivalent_code.txt'));
verifyEqual(tc, numel(clustering_cache_keys(S, K)), 3);
K.method = 'kmeans_correlation';
verifyEqual(tc, numel(clustering_cache_keys(S, K)), 2);
end

function test_kmeans_correlation_stops_on_constant_windows(tc)
% a window with the same value on every edge has no correlation with any
% state: cluster_kmeans_correlation stops on it with either engine, for
% constants whose mean is not exact in floating point (MATLAB's own
% criterion, a centred norm at most eps of the largest, lets most of them
% through with thousands of edges); a window that only nearly is constant
% is clustered
rng(32);
p = 2278;  n = 60;                                     % the edges of 68 regions
X = 0.4 + 0.1 * randn(p, n);
opts = struct('reps', 2, 'max_iterations', 50);
for v = [0.3 0.5 1/3 0.123456]
    Y = X;  Y(:, 7) = v;
    Y = Y ./ vecnorm(Y, 2, 1);                         % as window_matrix gives them
    for engine = {'fast', 'toolbox'}
        verifyError(tc, @() cluster_kmeans_correlation(Y, 3, setfield(opts, 'engine', engine{1})), ... %#ok<SFLD>
            'stage3:constant_windows');
    end
end
Y = X;  Y(:, 7) = 0.3 + 1e-6 * randn(p, 1);
Y = Y ./ vecnorm(Y, 2, 1);
rng(1, 'twister');
R = cluster_kmeans_correlation(Y, 3, setfield(opts, 'engine', 'fast')); %#ok<SFLD>
verifyEqual(tc, size(R.L_all{1}), [1 n]);
verifyTrue(tc, all(isfinite(R.Z_all{1}(:))));
end

function test_fit_measures_without_pairwise_matrices(tc)
% KL_nrm and CV computed without the cluster x cluster matrices equal the
% values of calc_fitmeas (Microstate EEGlab toolbox)
rng(6);
X = randn(30, 600);
[~, ~, Res] = modkmeans(X, 3:6, struct('reps', 3, 'verbose', 0));
[~, KL_nrm, ~, CV] = calc_fitmeas(X, Res.A_all, Res.L_all);
E = calc_criteria_ignoring_no_members(X, Res.A_all, Res.L_all, 3:6, struct('polarity', 'signed', 'max_pairwise', 0));
verifyEqual(tc, E.KL_nrm, KL_nrm, 'AbsTol', 1e-8, 'RelTol', 1e-8);
verifyEqual(tc, E.CV, CV, 'RelTol', 1e-10);
end

function test_choose_k_flags_alternatives(tc)
% the stability rule and the solutions nearly as stable (k = 3 chosen,
% k = 5 close behind, k = 4, 6, 7 well below)
st = [0.605 0.462 0.575 0.416 0.426];
[i, alt] = choose_k(st, 3:7, 0.1);
verifyEqual(tc, i, 1);
verifyEqual(tc, alt, 5);
[i, alt] = choose_k(st, 3:7, 0);                        % 0: no flag
verifyEqual(tc, i, 1);
verifyEmpty(tc, alt);
[i, alt] = choose_k(st, 3:7, 0.1, 5);                   % S.k_fixed: the rule's choice becomes the alternative
verifyEqual(tc, i, 3);
verifyEqual(tc, alt, 3);
[i, alt] = choose_k([0.80 0.79 0.50], 3:5, 0.1);        % within 0.02: the larger k, the other flagged
verifyEqual(tc, i, 2);
verifyEqual(tc, alt, 3);
verifyError(tc, @() choose_k(st, 3:7, 0.1, 8), 'choose_k:k_fixed');
% no stable states (best below 0.6): the most stable k, not the largest within
% 0.02, which would follow the top of NCs (stabilities of an unstable band)
un = [0.112 0.110 0.105 0.089 0.097];
[i, alt] = choose_k(un, 3:7, 0.1);
verifyEqual(tc, i, 1);
verifyEqual(tc, alt, 4:7);
verifyEqual(tc, choose_k(un, 3:7, 0.1, [], 0.1), 5);    % a lower threshold: the rule within 0.02 again
verifyEqual(tc, choose_k(un, 3:7, 0.1, 6), 4);          % S.k_fixed still wins
verifyEqual(tc, choose_k([0.60 0.59 0.30], 3:5, 0.1), 2);   % at the threshold: the rule within 0.02
end

function test_choose_k_null_excess(tc)
% S.k_rule = 'null_excess': the fewest states more stable than every null
% of the continuum test (above true), whatever the tolerance rule would
% take; none above them: the tolerance rule (above false); S.k_fixed wins
st = [1 0.99 0.985 0.50 0.40];
verifyEqual(tc, choose_k(st, 3:7, 0.1), 3);                          % tolerance: k = 5
[i, alt, above] = choose_k(st, 3:7, 0.1, [], 0.6, [false true true false false]);
verifyEqual(tc, i, 2);
verifyTrue(tc, above);
verifyEqual(tc, alt, [3 5]);
[i, ~, above] = choose_k(st, 3:7, 0.1, [], 0.6, false(1, 5));
verifyEqual(tc, i, 3);
verifyFalse(tc, above);
[i, ~, above] = choose_k(st, 3:7, 0.1, 7, 0.6, [true false false false false]);
verifyEqual(tc, i, 5);
verifyFalse(tc, above);
[i, ~, above] = choose_k([0.3 0.2 0.25 0.1 0.1], 3:7, 0.1, [], 0.6, [false false true false false]);
verifyEqual(tc, i, 3);                                               % below 0.6, yet above the nulls
verifyTrue(tc, above);
end

function test_k_choice_rules(tc)
% unstructured data: the default choice is the lower median of the
% criteria's optima; the meta-criterion never takes a K whose ranks are
% identical (IQR 0) unless every criterion ranks it best
rng(7);
X = randn(40, 1500);
X = X ./ vecnorm(X, 2, 1);
[~, ~, Res] = modkmeans(X, 3:7, struct('reps', 3, 'verbose', 0));
E = calc_criteria_ignoring_no_members(X, Res.A_all, Res.L_all, 3:7);
v = sort(E.votes);
verifyEqual(tc, E.optClu, v(ceil(numel(v) / 2)));
verifyEqual(tc, numel(E.votes), 10);
M = calc_criteria_ignoring_no_members(X, Res.A_all, Res.L_all, 3:7, struct('k_selection', 'meta_criterion'));
i = M.indOptClu;
verifyTrue(tc, M.IQRCrit(i) > 0 || all(M.rnkCrit(i, :) == 5));
end

function test_energy_entropy(tc)
S = tc.TestData.S;
S.signal_entropy_dir = fullfile(S.toolboxes, 'GitHub resources', 'NMF_neurodevelopment-master', 'matlab_functions');
assumeTrue(tc, isfile(fullfile(S.signal_entropy_dir, 'signal_entropy.m')), 'NMF_neurodevelopment toolbox not installed (optional)');
rng(8);
t = [abs(randn(1, 200)) + 1, abs(randn(1, 200)) + 1; zeros(1, 200), -abs(randn(1, 200)) - 1];
[energy, entropy] = normalized_energy_entropy(t, 2, [1 201], [200 400], S.signal_entropy_dir);
verifyTrue(tc, isnan(energy(2, 1)) && isnan(entropy(2, 1)));      % state never active for subject 1
verifyTrue(tc, all(energy(:, 2) >= 1));                           % mean of squares of values with mean 1
verifyTrue(tc, all(isfinite(entropy(:, 2))));
verifyTrue(tc, contains(which('histogram'), matlabroot));          % MATLAB's histogram not shadowed after the call
end

function test_threshold_keeps_top_edges(tc)
C = zeros(6);
C(2, 1) = 0.9;  C(3, 1) = 0.9;  C(4, 2) = 0.5;  C(6, 5) = -0.95;     % ties and a negative edge
C = C + C' + eye(6);                                                  % diagonal of ones (as some connectivity files have)
T = threshold_FCmat(C, 1 - 3 / 15, 'thresh_conn');                    % top 3 of 15 edges
verifyEqual(tc, nnz(~isnan(T)) / 2, 3);
verifyEqual(tc, T(6, 5), -0.95);
verifyTrue(tc, all(isnan(diag(T))));
end

function test_graph_metrics_equal_bct(tc)
rng(9);
n = 12;  W = zeros(n, n, 3);
for k = 1:3
    A = rand(n);  A = (A + A') / 2;  A(1:n + 1:end) = 0;  W(:, :, k) = A;
end
G = gt_window_metrics(W);
verifyFalse(tc, isfield(G, 'small_world'));                     % not computed
for k = 1:3
    A = W(:, :, k);
    verifyEqual(tc, G.strength(k), mean(strengths_und(A)), 'AbsTol', 1e-12);
    verifyEqual(tc, G.clustering(k), mean(clustering_coef_wu(A)), 'AbsTol', 1e-12);
    verifyEqual(tc, G.path_length(k), charpath(distance_wei(weight_conversion(A, 'lengths')), 0, 0), 'AbsTol', 1e-12);
end
end

function test_language_lists_matched_by_name(tc)
S = tc.TestData.S;
L = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat'), 'Scouts');
labels = {L.Scouts.Label};
W = rand(68);  W = (W + W') / 2;
opt = struct('cCAT', 1, 'language_file', S.language_file);
R = extract_language_GT_metrics(opt, {1}, W, {W}, 1, labels);
verifyEqual(tc, numel(R.NodesLang), 16);
verifyEqual(tc, numel(R.NodesExtLang), 44);
verifyTrue(tc, all(ismember({'parsopercularis L', 'superiortemporal R'}, R.NodesLang)));
% shuffled atlas order gives the same values (no row-order dependence)
p = randperm(68);
R2 = extract_language_GT_metrics(opt, {1}, W(p, p), {W(p, p)}, 1, labels(p));
verifyEqual(tc, R2.MeanStrLang{1}, R.MeanStrLang{1}, 'AbsTol', 1e-12);
end

function test_cvik_index_with_either_version(tc)
% cvi_index calls the CVIK copy validated with the pipeline (labels, X, K)
% and the published CVIK (labels, X) alike: the published one is called
% without K when every cluster has members, and a solution with an empty
% cluster or a single cluster gets the validated copy's -Inf (indices to
% maximise) or +Inf (to minimise) without calling it
edited = @(labels, X, K, varargin) K;
published = @(labels, X, varargin) 100 + numel(varargin);
L = [1 1 2 2 3 3]';  X = randn(6, 4);          % labels as a column, windows x features (as the pipeline)
for name = {'ch', 'db2', 'pbm', 'sdbw', 'sf', 'sv', 'xb', 'wb'}
    worst = Inf;
    if ismember(name{1}, {'ch', 'pbm', 'sf', 'sv'}), worst = -Inf; end
    verifyEqual(tc, cvi_index(name{1}, L, X, 3, edited), 3);
    verifyEqual(tc, cvi_index(name{1}, L, X, 3, published), 100);
    verifyEqual(tc, cvi_index(name{1}, L, X, 4, published), worst);
    verifyEqual(tc, cvi_index(name{1}, ones(6, 1), X, 1, published), worst);
end
end

function test_cvik_index_rule_equals_the_validated_copy(tc)
% with the validated CVIK copy on the path: its value, called directly,
% equals cvi_index's for a published-style call (labels, X), with and
% without an empty cluster
assumeEqual(tc, nargin(@chindex), -4, ...
    'The validated CVIK copy is not on the path (the published one takes no number of clusters): reference check skipped');
rng(9);
X = [randn(40, 5); randn(40, 5) + 3; randn(40, 5) - 3];
L = [ones(40, 1); 2 * ones(40, 1); 3 * ones(40, 1)];
for name = {'ch', 'db2', 'pbm', 'sdbw', 'sf', 'sv', 'xb', 'wb'}
    fun = str2func([name{1} 'index']);
    for K = [3 4]                                   % K = 4: cluster 4 has no members
        as_published = @(labels, X) fun(labels, X, K);
        verifyEqual(tc, cvi_index(name{1}, L, X, K, as_published), fun(L, X, K), ...
            sprintf('%s, K = %d', name{1}, K));
        verifyEqual(tc, cvi_index(name{1}, L, X, K), fun(L, X, K));
    end
end
end

function test_window_matrix_checks_the_windows(tc)
% Unit-norm windows; a window with NaN or one
% that is zero on every edge stops stage 3 naming its recording (a zero
% window passes a NaN check and would crash modkmeans obscurely); for a
% correlation clustering, so does a window with the same value on every edge
rng(3);
W = rand(10, 6);                                        % 10 windows x 6 edges
X = window_matrix(W, [4 6], {'rec1', 'rec2'});
verifyEqual(tc, vecnorm(X, 2, 1), ones(1, 10), 'AbsTol', 1e-12);
verifyEqual(tc, X(:, 3), W(3, :)' / norm(W(3, :)), 'AbsTol', 1e-12);
W2 = W;  W2(7, :) = 0;
verifyError(tc, @() window_matrix(W2, [4 6], {'rec1', 'rec2'}), 'stage3:zero_windows');
try, window_matrix(W2, [4 6], {'rec1', 'rec2'}); catch err, verifySubstring(tc, err.message, 'rec2'); end
W3 = W;  W3(2, 4) = NaN;
verifyError(tc, @() window_matrix(W3, [4 6], {'rec1', 'rec2'}), 'stage3:nonfinite');
try, window_matrix(W3, [4 6], {'rec1', 'rec2'}); catch err, verifyEqual(tc, strfind(err.message, 'rec2'), []); end
W4 = W;  W4(5, :) = 0.3;                                % the same value on every edge, in rec2
verifyEqual(tc, size(window_matrix(W4, [4 6], {'rec1', 'rec2'})), [6 10]);              % cosine: a pattern
verifyEqual(tc, size(window_matrix(W4, [4 6], {'rec1', 'rec2'}, 'cosine')), [6 10]);
verifyError(tc, @() window_matrix(W4, [4 6], {'rec1', 'rec2'}, 'correlation'), 'stage3:constant_windows');
try, window_matrix(W4, [4 6], {'rec1', 'rec2'}, 'correlation'); catch err, verifySubstring(tc, err.message, 'rec2'); end
verifyEqual(tc, window_matrix(W, [4 6], {'rec1', 'rec2'}, 'correlation'), X);
end

function test_stage3_memory_counts_the_surrogate_test(tc)
% the memory stage 3 prints: about 4 doubles per window and edge for the
% clustering; with the surrogate test about 6, plus the region signals of
% every recording in single precision, read from the sizes in stage 1's
% files (a recording without its file adds nothing); plus the continuum
% test's copulas (edges x edges, 3 copies, and one per kind of null on
% each parallel worker), only when that test runs
S = tc.TestData.S;
S.parallel = false;
S.results = tempname;
cleanup = onCleanup(@() rmdir(S.results, 's')); %#ok<NASGU>
tag_ma = [file_tag(S.montages{1}) '_' file_tag(S.atlases{1})];
subs = {'rec1', 'rec2'};
samples = [1000 1500];
for s = 1:2
    d = fullfile(S.results, 'Connectivity', 'Scouts time-series', subs{s});
    mkdir(d);
    src_data = zeros(68, samples(s));                    %#ok<NASGU> double, as stage 1 saves them
    save(fullfile(d, ['Scouts_eloreta_' tag_ma '.mat']), 'src_data', '-v7.3');
end
W = 500;  E = 2278;
S.null_test.n_surrogates = 0;
M = stage3_memory(S, W, E, subs, 'eloreta');
verifyEqual(tc, M.signals, 0);
verifyEqual(tc, M.need, 4 * 8 * W * E + 3 * 8 * E ^ 2);
S.null_test.n_surrogates = 19;
M = stage3_memory(S, W, E, subs, 'eloreta');
verifyEqual(tc, M.signals, 4 * 68 * sum(samples));
verifyEqual(tc, M.surrogate, 6 * 8 * W * E + 4 * 68 * sum(samples));
verifyEqual(tc, M.need, M.surrogate + 3 * 8 * E ^ 2);
verifyEqual(tc, stage3_memory(S, W, E, [subs {'rec3'}], 'eloreta').signals, M.signals);
verifyEqual(tc, stage3_memory(S, W, E, subs, 'lcmv').signals, 0);   % another inverse's files
S.continuum_test.n_null = 0;                                       % no continuum test: no copula
verifyEqual(tc, stage3_memory(S, W, E, subs, 'eloreta').need, M.surrogate);
S.continuum_test.n_null = 19;  S.parallel = true;  S.max_workers = 3;   % 3 workers, 2 kinds each
verifyEqual(tc, stage3_memory(S, W, E, subs, 'eloreta').continuum, 3 * 8 * E ^ 2 + 3 * 2 * 8 * E ^ 2);
end

function test_state_checks_in_one_row(tc)
% stage 3's checks of the states in one row (state_checks): Cramer's V of
% recording x state equal to its definition, the share of recordings
% sitting in one state, the failed checks named, a warning for each new
% one (surrogates, k at the largest of S.NCs, states that follow the
% recordings), and checks that were not run left empty
S = tc.TestData.S;
S.k_fixed = [];
r = struct();
r.evalCrit = struct('optClu', 3, 'stability', table((3:5)', [0.9; 0.8; 0.7], 'VariableNames', {'K', 'stability'}));
r.null_test = table(["mean_fit"; "CH"], ["test"; "descriptive"], [0.5; 10], [0.45; 9], [0.01; 1], ...
    [5; 1], [0.05; NaN], [0.05; 1], [0.09; NaN], [19; 19], 'VariableNames', ...
    {'criterion', 'role', 'real', 'surrogate_mean', 'surrogate_sd', 'z', 'p', 'excess', 'relative_excess', 'n_surrogates'});
r.continuum_test = table([3; 3; 3], ["gain"; "gain"; "stability"], ["recording"; "pooled"; "recording"], ...
    [0.2; 0.2; 0.9], [0.1; 0.15; 0.5], 'VariableNames', {'k', 'measure', 'null', 'real', 'null_max'});
rng(4);
r.sub_trials = [100; 100; 100; 100];
r.labels = randi(3, 1, 400);                                  % no dependence on the recording
r.anticorrelated_windows = 0.01;
T = verifyWarningFree(tc, @() state_checks(S, r, 3:7, 'stability', 'x'));
verifyEqual(tc, T.failed, "");
rec = repelem((1:4)', 100);
O = accumarray([rec, r.labels(:)], 1);
E = sum(O, 2) * sum(O, 1) / 400;
verifyEqual(tc, T.recording_V, sqrt(sum((O - E) .^ 2 ./ E, 'all') / (400 * 2)), 'AbsTol', 1e-12);
verifyEqual(tc, [T.stable, T.above_surrogates, T.clusters], ["true", "true", "true"]);
verifyEqual(tc, T.continuum_margin, 0.05, 'AbsTol', 1e-12);
verifyTrue(tc, isnan(T.anticorrelated_max_state));          % not computed (polarity kept, or earlier results)
r.anticorrelated_by_state = [0.02, 0.09, NaN];
verifyEqual(tc, state_checks(S, r, 3:7, 'stability', 'x').anticorrelated_max_state, 0.09);
% surrogates not exceeded, k the largest tried, recordings in their own states
r2 = r;
r2.null_test.p(1) = 0.3;
r2.evalCrit.optClu = 5;
r2.labels = [ones(1, 95), 2 * ones(1, 5), 2 * ones(1, 100), 3 * ones(1, 100), randi(3, 1, 100)];
w = warning('off', 'all');  c = onCleanup(@() warning(w));
T2 = state_checks(S, r2, 3:5, 'stability', 'x');
clear c
verifyEqual(tc, T2.recordings_one_state, 0.75);
verifyGreaterThan(tc, T2.recording_V, 0.5);
verifyEqual(tc, T2.failed, "not above surrogates; k at the largest of S.NCs; states follow the recordings");
verifyWarning(tc, @() state_checks(S, r2, 3:5, 'stability', 'x'), 'stage3:null');
r3 = r;  r3.evalCrit.optClu = 5;
verifyWarning(tc, @() state_checks(S, r3, 3:5, 'stability', 'x'), 'stage3:k_max');
S3 = S;  S3.k_fixed = 5;                                      % fixed by the user: not the rule's choice
verifyFalse(tc, state_checks(S3, r3, 3:5, 'S.k_fixed', 'x').k_at_grid_max);
r4 = r;  r4.labels = r2.labels;
verifyWarning(tc, @() state_checks(S, r4, 3:7, 'stability', 'x'), 'stage3:recordings');
% checks not run: empty, not failed
r5 = r;  r5.null_test = table();  r5.continuum_test = table();  r5.evalCrit = rmfield(r.evalCrit, 'stability');
T5 = state_checks(S, r5, 3:7, 'median_vote', 'x');
verifyTrue(tc, ismissing(T5.above_surrogates) && ismissing(T5.clusters) && ismissing(T5.stable) && isnan(T5.stability));
verifyEqual(tc, T5.failed, "");
end

function test_anticorrelated_windows_per_state(tc)
% the share of windows anti-correlated with their state's map, overall and
% in each state: a state that holds a pattern and its opposite (8 of its 40
% windows the opposite) shows it even when the overall share is small
rs = RandStream('mt19937ar', 'Seed', 5);
maps = randn(rs, 30, 3);
L = [ones(1, 200), 2 * ones(1, 160), 3 * ones(1, 40)];
X = maps(:, L) + 0.1 * randn(rs, 30, numel(L));
flip = 360 + (1:8);                                          % windows of state 3: the opposite pattern
X(:, flip) = -X(:, flip);
[overall, by_state] = anticorrelated_windows(maps, X, L);
verifyEqual(tc, overall, 8 / 400, 'AbsTol', 1e-12);          % 2%: below the 5% of the warning
verifyEqual(tc, by_state, [0, 0, 8 / 40], 'AbsTol', 1e-12);  % 20% in state 3
[~, by_state] = anticorrelated_windows([maps, randn(rs, 30, 1)], X, L);
verifyTrue(tc, isnan(by_state(4)));                          % a state without windows
end

