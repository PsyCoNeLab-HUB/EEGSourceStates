function [T, D] = state_null_test(S, method, opts, K, X, subs, inv, band, fit)
%STATE_NULL_TEST Are the states more than stationary connectivity would give?
%   [T, D] = state_null_test(S, method, opts, K, X, subs, inv, band) builds
%   S.null_test.n_surrogates surrogate datasets and runs, on each, the
%   windowing and clustering of the real data at the chosen number of
%   states K:
%   - each recording's broadband region time series (stage 1, "Scouts
%     time-series", S.save_scouts) is phase-randomised piece by piece with
%     the SAME random phases for every region (multivariate phase
%     randomisation, Prichard & Theiler 1994, phase_randomise): every
%     spectrum and cross-spectrum is kept, so static connectivity,
%     including lagged coupling, and the short-window wPLI bias are
%     unchanged, but nothing changes over time;
%   - band-pass, analytic signal and edges as stage 1 (bandpass_pieces),
%     with each recording's own band edges as stage 1 used them (info.band_hz
%     of its output: fixed, or anchored on its IAF), windows of
%     S.state_conn (get_all_connectivity_mats), each window scaled to unit
%     norm, and the clustering method (S.clustering) at K with
%     S.null_test.reps restarts.
%   The real windows X (edges x windows, unit norm) are clustered again with
%   the same number of restarts, so both get the same search effort.
%   fit (optional; S.fit_windows): the windows of each recording that X
%   holds (cell, numbered within each recording; fit_window_selection):
%   each surrogate recording keeps the same windows. Default: all.
%   The test has one criterion, declared in advance:
%     mean_fit  mean similarity of the windows to their state's map
%               (|cosine| for modkmeans: the global map dissimilarity's
%               counterpart; correlation for kmeans_correlation)
%   with the one-sided permutation p = (1 + #{surrogates >= real}) / (n + 1),
%   which cannot go below 1/(n+1) (0.05 with the default 19 surrogates,
%   0.01 with 99).
%   A small p means that the windows cluster better than a stationary
%   process with the same connectivity would: the states reflect changes
%   over time, not only noise around one pattern. Not necessarily changes
%   of coupling: the surrogates also remove every change of power over time
%   (vigilance, artefacts, bursts of alpha), and a window's wPLI or PLV
%   depends on its signal-to-noise ratio, so power changes alone can make
%   the real windows cluster better (window_measures: power per state;
%   surrogate_variability). How much better is the
%   effect size: excess = real - surrogate mean, and relative_excess =
%   excess / (1 - surrogate mean), the share of the fit the surrogates
%   leave unexplained that the real windows gain (in real recordings the
%   excess can be small while z is large: a p at its minimum says little
%   on its own, and more surrogates only lower that minimum).
%   Descriptive only (no p, role
%   "descriptive"), on the windows aligned with their maps as
%   calc_criteria_ignoring_no_members computes them:
%     CH, DB    Calinski-Harabasz (higher = better) and Davies-Bouldin
%               (lower = better) of CVIK
%   T has one row per criterion: role, real value, the surrogates' mean
%   and SD, z = (real - mean) / SD (positive = clusters better than the
%   surrogates), p, excess, relative_excess.
%   D: band_hz (recordings x 2, the edges used), n_windows (real) and
%   n_windows_surrogate (the last surrogate), which are equal: the region
%   time series are checked against the windows' outputs (check_scouts),
%   and a recording whose surrogate has another number of windows than
%   its stage 1 outputs stops the test (state_null_test:windows).
if nargin < 9, fit = {}; end
nt = S.null_test;
tag_ma = [file_tag(S.montages{1}) '_' file_tag(S.atlases{1})];
So = S;
So.conn = {S.state_conn};                       % only the measure clustered
o = opts;
o.reps = nt.reps;
names = {'mean_fit', 'CH', 'DB'};
observed = criteria_at_k(X, K, method, o, S.seed);
null = nan(nt.n_surrogates, numel(names));
% the region signals of every recording, read once (single precision)
n = numel(subs);
TS = cell(n, 1);
for s = 1:n
    f = fullfile(S.results, 'Connectivity', 'Scouts time-series', subs{s}, ['Scouts_' inv '_' tag_ma '.mat']);
    if ~isfile(f)
        error('state_null_test:scouts', ['%s not found: the surrogate test needs the region time series ' ...
            'of stage 1 (S.save_scouts = true), or set S.null_test.n_surrogates = 0'], f);
    end
    c = fullfile(S.results, 'Connectivity', 'cmats', subs{s}, sprintf('cmats_%s_%s_%s.mat', inv, tag_ma, band));
    w = load(c, 'info');
    TS{s} = check_scouts(f, w.info, {'src_data', 'srate', 'segments', 'onset_s'});   % those of these windows
    TS{s}.src_data = single(TS{s}.src_data);
    TS{s}.n_windows = numel(w.info.windows{S.co}.first_sample);   % of the clustered measure (stage1_outputs)
    TS{s}.band_hz = w.info.band_hz;               % this recording's edges (fixed or IAF-anchored)
    TS{s}.band_ref = [];                          % anchored: the band at IAF 10 Hz (windows, filter)
    if isfield(w.info, 'band_ref'), TS{s}.band_ref = w.info.band_ref; end
end
% recordings in parallel when possible; each recording has its own random
% substream, so the surrogates do not depend on how the work is shared
use_pool = S.parallel && n > 1 && ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox');
if use_pool && isempty(gcp('nocreate'))
    parpool('Processes', min(n, S.max_workers));
end
n_surr = NaN;
for m = 1:nt.n_surrogates
    Xs = cell(1, n);
    if use_pool
        parfor s = 1:n
            Xs{s} = surrogate_windows(TS{s}, S.seed + 1000 + m, s, So);
        end
    else
        for s = 1:n
            Xs{s} = surrogate_windows(TS{s}, S.seed + 1000 + m, s, So);
        end
    end
    nw = cellfun(@(x) size(x, 2), Xs);
    bad = find(nw(:) ~= cellfun(@(t) t.n_windows, TS(:)), 1);
    if ~isempty(bad)                             % the region signals do not give stage 1's windows
        error('state_null_test:windows', ['%s: %d windows from its region time series, %d in its stage 1 ' ...
            'outputs: the region time series are not those of the windows; run stage 1 again with ' ...
            'S.save_scouts = true'], subs{bad}, nw(bad), TS{bad}.n_windows);
    end
    if ~isempty(fit)                             % the windows fitted, as the real ones
        Xs = cellfun(@(x, k) x(:, k), Xs, reshape(fit, size(Xs)), 'UniformOutput', false);
    end
    Xs = double([Xs{:}]);
    n_surr = size(Xs, 2);
    null(m, :) = criteria_at_k(Xs ./ vecnorm(Xs, 2, 1), K, method, o, S.seed);
    fprintf('  surrogate %d/%d: mean fit %.4f (real %.4f)\n', m, nt.n_surrogates, null(m, 1), observed(1));
end
mu = mean(null, 1);
p = nan(1, numel(names));                        % the test: mean fit only
p(1) = (1 + sum(null(:, 1) >= observed(1))) / (nt.n_surrogates + 1);
z = (observed - mu) ./ std(null, 0, 1);
z(strcmp(names, 'DB')) = -z(strcmp(names, 'DB'));   % positive z = better clustering than the surrogates
excess = observed - mu;
rel = nan(1, numel(names));
rel(1) = excess(1) / (1 - mu(1));                % mean fit is at most 1
role = ["test", "descriptive", "descriptive"];
T = table(string(names)', role', observed', mu', std(null, 0, 1)', z', p', excess', rel', ...
    'VariableNames', {'criterion', 'role', 'real', 'surrogate_mean', 'surrogate_sd', 'z', 'p', ...
                      'excess', 'relative_excess'});
T.K = repmat(K, height(T), 1);
T.n_surrogates = repmat(nt.n_surrogates, height(T), 1);
T.method = repmat(string(method.name), height(T), 1);
D = struct('band_hz', cell2mat(cellfun(@(t) t.band_hz(:)', TS, 'UniformOutput', false)), ...
    'n_windows', size(X, 2), 'n_windows_surrogate', n_surr);
end

function X = surrogate_windows(ts, seed, s, S)
% one recording: phase-randomised piece by piece (substream s of the
% surrogate's stream), then band-pass, analytic signal and windows as stage 1
rs = RandStream('mrg32k3a', 'Seed', seed);
rs.Substream = s;
seg = ts.segments;
Y = double(ts.src_data);
for k = 1:size(seg, 1)
    r = seg(k, 1):seg(k, 2);
    Y(:, r) = phase_randomise(Y(:, r), rs);
end
S.band_ref = ts.band_ref;                            % as stage 1 (cycles_centre)
[Z, segz] = bandpass_pieces(Y, ts.srate, ts.band_hz(1), ts.band_hz(2), seg, ts.onset_s, S);
cm = get_all_connectivity_mats(Z, ts.srate, ts.band_hz(1), ts.band_hz(2), segz, S);
W = permute(cm{1}, [2 3 1]);                         % regions x regions x windows
low = tril(true(size(W, 1)), -1);
W = reshape(W, [], size(W, 3));
X = single(W(low(:), :));
end

function v = criteria_at_k(X, K, method, opts, seed)
% cluster the windows at K (seeded as stage 3) and score the partition
rng(seed + K, 'twister');
R = method.fit(X, K, opts);
A = R.A_all{1};
L = R.L_all{1}(:)';
Sim = state_similarity(A, X, method);
idx = L + size(A, 2) * (0:numel(L) - 1);
mean_fit = mean(Sim(idx));
Xs = X;
if strcmp(method.similarity, 'correlation')
    Xs = X - mean(X, 1);
    Xs = Xs ./ vecnorm(Xs, 2, 1);
end
if strcmp(method.polarity, 'ignore')            % windows aligned with their maps, as the criteria
    Zs = A' * Xs;
    sgn = sign(Zs(idx));
    sgn(sgn == 0) = 1;
    Xs = Xs .* sgn;
end
Xi = Xs';
v = [mean_fit, real(cvi_index('ch', L', Xi, K)), real(cvi_index('db2', L', Xi, K))];
end
