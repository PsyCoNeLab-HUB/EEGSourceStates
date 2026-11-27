function T = continuum_test(S, method, cfg, W, sub_trials, subs_group, K)
%CONTINUUM_TEST Do the windows form clusters, or a continuum that the clustering divides?
%   T = continuum_test(S, method, cfg, W, sub_trials, subs_group, K)
%   W           windows x edges, the connectivity of every window as stage 1
%               gave it (recordings one after the other, sub_trials windows each)
%   subs_group  group of each recording; K: the number of states analysed
%               ([]: every k of cfg.NCs has its bimodality row, for the
%               rule S.k_rule = 'null_excess', which reads the stability
%               rows before k is chosen; stage 3 then keeps the row of the
%               k chosen)
%   cfg         the clustering settings of stage 3 (NCs, max_iterations, engine)
%   A clustering divides any cloud of windows, reproducibly too (along its
%   longest axes), so neither the fit nor the split-half stability that
%   chose K tell clusters from a continuum. Here a sample of the windows
%   (S.continuum_test.n_windows, evenly from the recordings) is compared
%   with datasets that have no clusters by construction but the same
%   distribution of every edge and the same dependence between edges: a
%   Gaussian copula of the windows (the logic of SigClust, Liu et al. 2008,
%   with each edge's own distribution kept), drawn n_null times for each
%   kind of S.continuum_test.nulls:
%     'recording'  each recording's mean pattern kept, the copula drawn for
%                  the windows' change from it (clusters within recordings,
%                  beyond the recordings' own patterns); a value outside
%                  the edge's range in the windows is set to its nearest
%                  end (e.g. wPLI >= 0 and never exactly 0, which modkmeans'
%                  scaling of its first maps cannot take). One copula for
%                  the changes of all the recordings: a recording whose
%                  windows vary more (or along other edges) than the others
%                  is not kept as such (each recording's own copula would
%                  need more windows than the sample has per recording)
%     'pooled'     one copula for all the windows (any clusters, also of
%                  recordings that differ from each other)
%   The sample and every null are clustered as stage 3 does (the method of
%   S.clustering, windows at unit norm, numbers of states cfg.NCs,
%   S.continuum_test.reps restarts) and measured by
%     gain        (R2_k - R2_1) / (1 - R2_1): the share of what one state
%                 leaves unexplained that k states explain (R2 the
%                 method's fit; one state, its best single map)
%     stability   median ARI between two halves of the recordings (k_stability:
%                 S.continuum_test.splits splits, stab_reps restarts)
%     bimodality  Sarle's coefficient of the windows projected on the axis
%                 joining two of the K maps, mean over the pairs (> 0.555:
%                 bimodal)
%   T: one row per null kind and number of states, with the real value, the
%   nulls' mean, SD, minimum and maximum, and p = (1 + #nulls >= real) /
%   (1 + n_null); the bimodality row has k = K. With clusters the real gain
%   exceeds every null; on a cloud like the nulls it does not. A gain above
%   the nulls shows structure the copula does not keep, not necessarily
%   clusters: in simulation a continuum with corners (mixtures of three
%   patterns) and recordings stretched along their own directions exceeded
%   every null too (docs/validation.md, simulation/k_rule_calibration.m).
%   The nulls run on
%   parallel workers (S.parallel), as many as half the memory free at the
%   start allows at about 10 copies of the sample per worker (the sample,
%   the two copulas' sorted values, a null and the clustering's copies; 10.5
%   measured with the MATLAB worker itself) plus the copulas' bases, edges x
%   edges per kind of null, which every worker receives: memory taken later by other
%   programs is not counted. The log gives the windows drawn per recording
%   (fewer than S.continuum_test.n_windows / recordings in recordings with
%   fewer windows) and the workers' memory.
%   Random numbers: stream mrg32k3a of S.seed; the sample of windows from
%   its substream 1, null j (whatever worker draws it) from substream j + 1.
o = S.continuum_test;
rs = RandStream('mrg32k3a', 'Seed', S.seed);
nrec = numel(sub_trials);
per = max(1, floor(o.n_windows / nrec));
stop = cumsum(sub_trials(:));  start = stop - sub_trials(:) + 1;
pick = cell(nrec, 1);
for s = 1:nrec                                   % evenly from the recordings
    n = sub_trials(s);
    pick{s} = start(s) - 1 + sort(randperm(rs, n, min(per, n)));
end
nw = cellfun(@numel, pick);
X = double(W(cat(2, pick{:}), :));
rec = repelem((1:nrec)', nw);
opts = struct('reps', o.reps, 'max_iterations', cfg.max_iterations, 'engine', cfg.engine);
NCs = cfg.NCs;
fprintf('Continuum test: %d windows (%s per recording), %d nulls of each kind (%s)\n', size(X, 1), per_text(nw), ...
    o.n_null, strjoin(o.nulls, ', '));
t0 = tic;
obs = cluster_stats(X, nw, subs_group, NCs, K, method, opts, o, S.seed);
fprintf('Continuum test: data clustered (%.0f s)\n', toc(t0));
% the copulas (their eigenvectors) once per kind; the nulls in parallel
jobs = struct('kind', {}, 'm', {});
E = struct();
for v = 1:numel(o.nulls)
    switch o.nulls{v}
        case 'pooled'
            E.pooled = copula_basis(X);
        case 'recording'
            M = splitapply(@(x) mean(x, 1), X, rec);
            E.recording = copula_basis(X - M(rec, :));
            E.recording.M = M;
            E.recording.lo = min(X, [], 1);  E.recording.hi = max(X, [], 1);
    end
    for m = 1:o.n_null, jobs(end + 1) = struct('kind', o.nulls{v}, 'm', m); end %#ok<AGROW>
end
n_workers = 0;
if S.parallel && ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox') && numel(jobs) > 1
    mem = available_memory();
    per_worker = 8 * numel(X) * 10 + ...              % about 10 copies of the sample per worker, and the
        numel(o.nulls) * 8 * size(X, 2) ^ 2;          % copulas (edges x edges per kind) sent to each
    by_memory = inf;
    if ~isnan(mem), by_memory = max(1, floor(0.5 * mem / per_worker)); end
    n_workers = min([S.max_workers, numel(jobs), by_memory]);
    if n_workers > 1 && isempty(gcp('nocreate')), parpool('Processes', n_workers); end
    p = gcp('nocreate');
    if n_workers > 1 && ~isempty(p), n_workers = min(n_workers, p.NumWorkers); end
    free = 'free memory unknown';
    if ~isnan(mem), free = sprintf('%.1f GB free at the start', mem / 2^30); end
    fprintf('Continuum test: %d workers, about %.1f GB each, %.1f GB in all (%s)\n', ...
        max(n_workers, 1), per_worker / 2^30, max(n_workers, 1) * per_worker / 2^30, free);
end
N = cell(numel(jobs), 1);
seed = S.seed;
t0 = tic;
parfor (j = 1:numel(jobs), n_workers)
    r = RandStream('mrg32k3a', 'Seed', seed);
    r.Substream = j + 1;                          % substream 1 drew the sample of windows
    Xn = null_sample(X, rec, E.(jobs(j).kind), jobs(j).kind, r);
    N{j} = cluster_stats(Xn, nw, subs_group, NCs, K, method, opts, o, seed);
end
fprintf('Continuum test: %d nulls (%.0f s)\n', numel(jobs), toc(t0));
N = [N{:}];
rows = {};
for v = 1:numel(o.nulls)
    in = strcmp({jobs.kind}, o.nulls{v});
    for i = 1:numel(NCs)
        g = arrayfun(@(n) n.gain(i), N(in));  st = arrayfun(@(n) n.stability(i), N(in));
        rows(end + 1, :) = [{string(o.nulls{v}), NCs(i), "gain"}, summary_row(obs.gain(i), g)]; %#ok<AGROW>
        rows(end + 1, :) = [{string(o.nulls{v}), NCs(i), "stability"}, summary_row(obs.stability(i), st)]; %#ok<AGROW>
    end
    Ks = K;
    if isempty(K), Ks = NCs; end
    for i = 1:numel(Ks)
        b = arrayfun(@(n) n.bimodality(i), N(in));
        rows(end + 1, :) = [{string(o.nulls{v}), Ks(i), "bimodality"}, summary_row(obs.bimodality(i), b)]; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'null', 'k', 'measure', 'real', 'null_mean', 'null_sd', 'null_min', ...
    'null_max', 'p'});
T.Properties.UserData = struct('R2_1', obs.R2_1, 'R2', obs.R2, 'n_windows', size(X, 1));
end

function s = per_text(nw)
% the windows drawn per recording: one number, or the range and median
if min(nw) == max(nw), s = sprintf('%d', nw(1));
else, s = sprintf('%d to %d, median %g', min(nw), max(nw), median(nw));
end
end

function row = summary_row(real, null)
row = {real, mean(null), std(null), min(null), max(null), (1 + nnz(null >= real)) / (1 + numel(null))};
end

function st = cluster_stats(X, nw, grp, NCs, K, method, opts, o, seed)
% gain, stability and bimodality of one set of windows (windows x edges)
Xu = (X ./ vecnorm(X, 2, 2))';                            % edges x windows, unit norm (stage 3)
R1 = run_clustering_by_k(Xu, 1, method, opts, seed, false, 1);
Rk = run_clustering_by_k(Xu, NCs, method, opts, seed, false, 1);
st.R2_1 = R1.R2;
st.R2 = Rk.R2(:)';
st.gain = (st.R2 - st.R2_1) / (1 - st.R2_1);
so = opts;  so.reps = o.stab_reps;
St = k_stability(Xu, nw, grp, NCs, method, so, seed, o.splits, false, 1);
st.stability = St.stability(:)';
Ks = K;
if isempty(K), Ks = NCs; end                              % every k (S.k_rule = 'null_excess')
st.bimodality = zeros(1, numel(Ks));
for i = 1:numel(Ks)
    A = Rk.A_all{NCs == Ks(i)};
    pairs = nchoosek(1:Ks(i), 2);
    bc = zeros(1, size(pairs, 1));
    for p = 1:size(pairs, 1)
        a = A(:, pairs(p, 1));  b = A(:, pairs(p, 2));
        if strcmp(method.polarity, 'ignore') && a' * b < 0, b = -b; end   % a map and its opposite are one state
        u = (a - b) / norm(a - b);
        bc(p) = sarle(u' * Xu);
    end
    st.bimodality(i) = mean(bc);
end
end

function b = sarle(x)
x = x(:);  n = numel(x);
g = skewness(x, 0);  k = kurtosis(x, 0) - 3;
b = (g ^ 2 + 1) / (k + 3 * (n - 1) ^ 2 / ((n - 2) * (n - 3)));
end

function E = copula_basis(X)
% each edge's sorted values and the eigenvectors of the Gaussian copula's
% correlation (normal scores of the ranks)
[N, p] = size(X);
[Xs, rk] = sort(X, 1);
U = zeros(N, p);
for j = 1:p, U(rk(:, j), j) = ((1:N)' - 0.5) / N; end
[V, D] = eig(corr(norminv(U)));
[d, i] = sort(max(diag(D), 0), 'descend');
E = struct('Xs', Xs, 'B', V(:, i) .* sqrt(d)');
end

function Xn = null_sample(X, rec, E, kind, r)
% windows drawn from the copula: each edge's values, the edges' dependence, no clusters
[N, p] = size(X);
Z = randn(r, N, p) * E.B';
idx = min(max(ceil(normcdf(Z) * N), 1), N);
Xn = E.Xs(idx + (0:p - 1) * N);
if strcmp(kind, 'recording')
    Xn = min(max(E.M(rec, :) + Xn, E.lo), E.hi);         % within each edge's range (e.g. wPLI > 0)
end
end
