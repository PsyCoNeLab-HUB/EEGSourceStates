function T = compare_runs(A, B, out, opts)
%COMPARE_RUNS Are the states of two stage 3 runs the same states, at the same moments?
%   T = compare_runs(A, B, out) or compare_runs(A, B, out, opts) compares
%   the states of run B with those of run A. A and B are structs with
%     S      the run's settings, as pipeline_settings gives them or through
%            setup_toolboxes (bns_run_dir(S) is its run folder,
%            stage1_outputs(S, S.inv{1}, band) its windows)
%     band   the band name (the states of S.inv{1}, band, S.state_conn)
%     name   a label for the tables
%     run_dir  (optional) the run folder, when it is not bns_run_dir(S)
%   or runs already loaded (fields maps, labels, subs, centre, half, conn,
%   X, roi, measure, atlas_file, K, name: what load_run below returns; used
%   by the tests). opts.block_s: block length of the reliability (10 s).
%   Recordings are paired by name (stage 1 folder); only those both runs
%   have are compared, and the counts are reported. Two runs with no
%   recording in common (two subsets: datasets, sites) are compared on the
%   maps, the backfit and the mean coverage of the matched states over each
%   run's own recordings; windows and the r of the coverage need recordings
%   in common and are NaN. Measures:
%     maps      B's states matched to A's (Hungarian assignment on |cos| of
%               the maps, polarity ignored as modkmeans does; on the signed
%               cos when both runs keep the sign, S.clustering =
%               'kmeans_correlation', where a pattern and its opposite are
%               two states; the map of a state left empty is all zero, its
%               cos 0): cos of the
%               matched maps (near 1 for any two maps when a common pattern
%               dominates) and r of their state-specific parts (map minus
%               its run's mean map), with A's nearest other state for
%               scale. When either run's maps are centred over the edges
%               (S.clustering = 'kmeans_correlation': centred, unit-norm
%               maps), both runs' maps are centred and normalised on the
%               edges compared before matching, so |cos| is the
%               correlation of the maps (column centred = true): against
%               modkmeans' maps the raw cos would be near 0 even for the
%               same partition, and a finer run's centred maps averaged
%               over coarser regions are centred no longer. When the atlases differ, the finer run's maps are
%               averaged over the edges of each pair of coarser regions
%               (edges inside a coarser region left out): each finer region
%               must lie inside one coarser region (95% of its vertices,
%               Brainstorm scout files on the same cortex); otherwise maps
%               and backfit are skipped and states are matched on the
%               windows' cross-tabulation (an error, compare_runs:match,
%               when no windows are paired: nothing to match the states on)
%     windows   each window of A paired with the window of B in the same
%               recording whose centre is nearest, if that window contains
%               A's centre: adjusted Rand index (ARI) of the two labelings,
%               and agreement of the matched states (same k only)
%     backfit   B's windows labelled with A's maps (A's backfitting rule:
%               largest |cos|, or with a signed clustering the largest
%               correlation of the centred windows), ARI with B's own labels: only for the
%               same regions and the same measure (S.state_conn)
%     coverage  per recording, r of the coverage of the matched states
%               (and their mean coverage in each run, over the recordings
%               in common, or over each run's own when there are none)
%     reliability  of each run (split_half_reliability: odd vs even blocks
%               of each recording; coverage, occurrence and duration per
%               state, mean, SD and CV of the windows' mean connectivity)
%   Writes in out: summary.txt, maps.csv, windows.csv, coverage.csv,
%   reliability.csv; T holds the same tables (and T.matching: 'maps' or
%   'windows').
%   Why: in real recordings, runs with other settings (another band,
%   other windows, another measure or atlas) can find maps close to the
%   main ones yet label the same moments almost independently, while
%   per-recording coverage stays reliable: whether two runs agree has to
%   be asked of the maps, the moments and the recordings separately.
%   Per-dataset (or per-site) replication: stage 3 on a subset of the
%   recordings (a subject table of that subset, S.subs_info, and its own
%   S.run_name), then compare_runs(all recordings, subset) and
%   compare_runs(subset 1, subset 2).
if nargin < 4, opts = struct(); end
if ~isfield(opts, 'block_s'), opts.block_s = 10; end
if isempty(which('split_half_reliability'))             % the pipeline's folders (setup_toolboxes adds them)
    here = fileparts(fileparts(mfilename('fullpath')));
    addpath(here);                                      % stage_folder
    addpath(fullfile(stage_folder(here, 'Analysis'), 'fun'));
end
if ~isfolder(out), mkdir(out); end
summary_file = fullfile(out, 'summary.txt');
if isfile(summary_file), delete(summary_file); end
diary(summary_file); diary on
cleanup = onCleanup(@() diary('off'));
need_X = can_backfit(A, B);
if ~isfield(A, 'maps'), A = load_run(A, false); end
if ~isfield(B, 'maps'), B = load_run(B, need_X); end
if ~isfield(A, 'signed'), A.signed = false; end         % runs given loaded: polarity ignored unless said
if ~isfield(B, 'signed'), B.signed = false; end
need_X = can_backfit(A, B);
[subs, ia, ib] = intersect(A.subs, B.subs, 'stable');
fprintf('A: %s, k = %d, %d recordings, %d windows\n', A.name, A.K, numel(A.subs), numel([A.labels{:}]));
fprintf('B: %s, k = %d, %d recordings, %d windows\n', B.name, B.K, numel(B.subs), numel([B.labels{:}]));
fprintf('%d recordings in both (only in A: %d, only in B: %d)\n', numel(subs), numel(A.subs) - numel(subs), ...
    numel(B.subs) - numel(subs));
if isempty(subs)
    fprintf(['No recording in common: maps, backfit and the mean coverage of the matched states over each run''s ' ...
        'own recordings; no windows paired in time, no r of the coverage\n']);
end

%% maps
[MA, MB, how] = common_maps(A, B);
mapsTab = table();
if isempty(MA)
    fprintf('Maps not compared: %s\n', how);
else
    if ~strcmp(how, ''), fprintf('Maps compared %s\n', how); end
    cA = is_centred(A.maps);  cB = is_centred(B.maps);
    centred = cA || cB;                         % kmeans_correlation's maps in either run: both centred and
    if centred                                  % normalised on the edges compared (|cos| = r)
        MA = centre_unit(MA);  MB = centre_unit(MB);
        if cA ~= cB
            fprintf(['Maps of %s centred over the edges, those of %s not: both centred and normalised before ' ...
                'matching (|cos| is then the correlation of the maps)\n'], ternary(cA, A.name, B.name), ternary(cA, B.name, A.name));
        elseif ~strcmp(how, '')
            fprintf('Maps of both runs centred over the edges: centred and normalised again on the regions compared\n');
        end
    end
    [P, mapsTab] = match_maps(MA, MB, A.name, B.name, A.signed && B.signed);
    mapsTab.centred = repmat(centred, height(mapsTab), 1);
end

%% windows paired in time
lA = [];  lB = [];
for i = 1:numel(subs)
    j = pair_in_time(A.centre{ia(i)}, B.centre{ib(i)}, B.half(ib(i)));
    ok = j > 0;
    lA = [lA, A.labels{ia(i)}(ok)]; %#ok<AGROW>
    lB = [lB, B.labels{ib(i)}(j(ok))]; %#ok<AGROW>
end
matching = 'maps';
if isempty(MA)                                         % states matched on the windows' cross-tabulation
    if isempty(lA)
        error('compare_runs:match', ['The states cannot be matched: their maps are not compared (%s) and no ' ...
            'windows are paired in time (%d recordings in common)'], how, numel(subs));
    end
    N = accumarray([lA(:), lB(:)], 1, [A.K, B.K]);
    P = matchpairs(-N, 1);
    matching = 'windows';
end
toA = zeros(1, B.K);  toA(P(:, 2)) = P(:, 1);           % B's states in A's numbering (unmatched: 0)
agree = NaN;
if A.K == B.K && ~isempty(lB), agree = mean(toA(lB) == lA); end
bf = NaN;
if need_X
    bf = adjusted_rand(backfit(cat(1, B.X{:}), A.maps, A.signed), [B.labels{:}]);
end
ari = NaN;
if ~isempty(lA), ari = adjusted_rand(lA, lB); end
winTab = table(string(A.name), string(B.name), A.K, B.K, numel(subs), numel(lA), ari, agree, bf, string(matching), ...
    'VariableNames', {'run_A', 'run_B', 'K_A', 'K_B', 'recordings', 'windows_paired', 'ari_time', 'agree_time', ...
    'ari_backfit_A_maps', 'matching'});

%% coverage of the matched states
if isempty(subs)                                       % each run's own recordings, no r
    cA = coverage(A.labels, A.K);  cB = coverage(B.labels, B.K);
else
    cA = coverage(A.labels(ia), A.K);  cB = coverage(B.labels(ib), B.K);
end
covTab = table();
for i = 1:size(P, 1)
    r = NaN;
    if ~isempty(subs), r = corr(cA(:, P(i, 1)), cB(:, P(i, 2))); end
    covTab = [covTab; table(string(A.name), string(B.name), P(i, 1), P(i, 2), mean(cA(:, P(i, 1))), ...
        mean(cB(:, P(i, 2))), r, 'VariableNames', ...
        {'run_A', 'run_B', 'state_A', 'state_B', 'coverage_A', 'coverage_B', 'r_recordings'})]; %#ok<AGROW>
end

%% reliability of each run
relTab = table();
for R = {A, B}
    t = split_half_reliability(R{1}.labels, R{1}.centre, R{1}.K, R{1}.conn, opts.block_s);
    relTab = [relTab; [table(repmat(string(R{1}.name), height(t), 1), 'VariableNames', {'run'}), t]]; %#ok<AGROW>
end

if height(mapsTab), fprintf('\n== Maps (B matched to A)\n'); disp(mapsTab(:, 3:end)); end
fprintf('\n== Windows paired in time (states matched by %s)\n', matching);
disp(winTab(:, 3:end));
if isempty(subs)
    fprintf('\n== Coverage of the matched states (each run''s own recordings: none in common, no r)\n');
else
    fprintf('\n== Coverage of the matched states, per recording\n');
end
disp(covTab(:, 3:end));
fprintf('\n== Reliability (odd vs even %g s blocks, Spearman-Brown r_sb)\n', opts.block_s);
for R = {A, B}
    t = relTab(relTab.run == string(R{1}.name), :);
    c = t.r_sb(t.measure == "coverage");
    fprintf('  %s: coverage mean %.3f (min %.3f), SD of mean connectivity %.3f\n', R{1}.name, mean(c, 'omitnan'), ...
        min(c), mean(t.r_sb(t.measure == "sd_conn")));
end
writetable(mapsTab, fullfile(out, 'maps.csv'));
writetable(winTab, fullfile(out, 'windows.csv'));
writetable(covTab, fullfile(out, 'coverage.csv'));
writetable(relTab, fullfile(out, 'reliability.csv'));
T = struct('maps', mapsTab, 'windows', winTab, 'coverage', covTab, 'reliability', relTab, 'matching', matching);
end

function tf = can_backfit(A, B)
% the same regions and the same measure: B's windows live in A's map space
if isfield(A, 'roi') && isfield(B, 'roi')
    tf = isequal(A.roi, B.roi) && strcmpi(A.measure, B.measure);
elseif isfield(A, 'S') && isfield(B, 'S')
    tf = isequal(A.S.atlases(1), B.S.atlases(1)) && strcmpi(A.S.state_conn, B.S.state_conn);
else
    tf = false;
end
end

function R = load_run(A, need_X)
% a run's states (maps: lower-triangle edges x K, unit norm, the run's state
% order), labels, window centres and half lengths, mean connectivity of each
% window and (need_X) the windows themselves, per recording of the run
S = A.S;
if ~isfield(S, 'co'), S = setup_toolboxes(S); end      % not yet checked: the stages' own setup
tag = sprintf('%s_%s_%s', S.inv{1}, A.band, S.conn{S.co});
d = bns_run_dir(S);
if isfield(A, 'run_dir') && ~isempty(A.run_dir), d = A.run_dir; end
f = fullfile(d, 'Results', ['CAT_IC_dyn_' tag '.mat']);
if ~isfile(f), error('compare_runs:run', 'No states of %s: %s', A.name, f); end
x = load(f, 'results');
res = x.results;
n = size(res.maps, 1);
low = tril(true(n), -1);
K = size(res.maps, 3);
M = reshape(res.maps, n * n, K);
nrm = vecnorm(M(low(:), :), 2, 1);
nrm(nrm == 0) = 1;                                  % a state left empty: its map stays all zero
R = struct('name', A.name, 'K', K, 'maps', M(low(:), :) ./ nrm, 'measure', S.state_conn, ...
    'signed', strcmp(run_polarity(res, S), 'signed'));
[subs, ~, ~, files] = stage1_outputs(S, S.inv{1}, A.band);
names = string(res.subjects(:));
[found, loc] = ismember(names, string(subs(:)));
if ~all(found)
    error('compare_runs:stage1', '%s: recordings of the states without stage 1 outputs: %s', A.name, strjoin(names(~found), ', '));
end
e = cumsum([0, res.sub_trials(:)']);
nr = numel(names);
[R.labels, R.centre, R.conn, R.X] = deal(cell(nr, 1));
R.half = nan(nr, 1);
R.subs = names;
co = S.co;
for i = 1:nr
    R.labels{i} = double(reshape(res.labels(e(i) + 1:e(i + 1)), 1, []));
    w = load(files{loc(i)}, 'cmats', 'info');
    if isfield(w.info, 'windows')                      % the windows of each measure
        win = w.info.windows{co};
    else                                               % older outputs: the phase measures' windows
        win = w.info.plv_wpli_windows;                 % (read only as a fallback: reading them first
    end                                                % fails for a run whose only phase measure is dwPLI)
    if numel(win.centre_s) ~= numel(R.labels{i})
        error('compare_runs:windows', '%s, %s: %d labels, %d windows', A.name, names(i), numel(R.labels{i}), numel(win.centre_s));
    end
    R.centre{i} = double(win.centre_s(:))';
    R.half(i) = double(win.samples) / double(w.info.srate) / 2;
    Ai = w.cmats{co};
    m = size(Ai, 2);
    Ai = reshape(Ai, size(Ai, 1), m * m);
    Ai = Ai(:, tril(true(m), -1));
    R.conn{i} = mean(double(Ai), 2);
    if need_X, R.X{i} = single(Ai); end
    if i == 1, R.roi = cellstr(w.info.roi_labels(:)); end
end
R.atlas_file = atlas_file(S);
end

function f = atlas_file(S)
% the scout file of the run's atlas, as stage 1 resolves it
f = S.atlases{1};
if strcmp(f, 'Desikan_Killiany_68')
    f = fullfile(S.root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat');
end
end

function c = is_centred(M)
% each map's mean over the edges zero, rounding aside (kmeans_correlation's maps)
c = all(abs(sum(M, 1)) <= 1e-9 * max(sum(abs(M), 1), realmin));
end

function M = centre_unit(M)
M = M - mean(M, 1);
M = M ./ max(vecnorm(M, 2, 1), realmin);         % an all-zero map (an empty state) stays zero
end

function t = ternary(c, a, b)
if c, t = a; else, t = b; end
end

function [MA, MB, how] = common_maps(A, B)
% both runs' maps over the same edges: as they are for the same regions,
% the finer run's averaged over the coarser regions otherwise
MA = A.maps;  MB = B.maps;  how = '';
if isequal(A.roi, B.roi), return; end
try
    if numel(A.roi) >= numel(B.roi)
        G = membership(A.atlas_file, A.roi, B.atlas_file, B.roi);
        MA = coarse_maps(A.maps, G);
        how = sprintf('on the %d regions of B (A''s %d regions averaged)', numel(B.roi), numel(A.roi));
    else
        G = membership(B.atlas_file, B.roi, A.atlas_file, A.roi);
        MB = coarse_maps(B.maps, G);
        how = sprintf('on the %d regions of A (B''s %d regions averaged)', numel(A.roi), numel(B.roi));
    end
catch err
    MA = [];  MB = [];
    how = sprintf('the regions differ and %s', err.message);
end
end

function G = membership(fine_file, fine_roi, coarse_file, coarse_roi)
% fine x coarse: 1 where a region of the finer atlas lies inside a region of
% the coarser one (at least 95% of its vertices), regions in the order of roi
F = scouts(fine_file);  C = scouts(coarse_file);
G = zeros(numel(fine_roi), numel(coarse_roi));
cl = {C.Label};
cv = arrayfun(@(c) c.Vertices(:), C, 'UniformOutput', false);
for i = 1:numel(fine_roi)
    a = F(strcmp({F.Label}, fine_roi{i}));
    if ~isscalar(a), error('compare_runs:atlas', 'region %s is not once in %s', fine_roi{i}, fine_file); end
    share = cellfun(@(v) mean(ismember(a.Vertices(:), v)), cv);
    [s, c] = max(share);
    if s < 0.95
        error('compare_runs:atlas', 'region %s lies in no single region of %s (at most %.0f%%)', fine_roi{i}, coarse_file, 100 * s);
    end
    k = find(strcmp(coarse_roi, cl{c}));
    if ~isscalar(k), error('compare_runs:atlas', 'region %s of %s is not among the run''s regions', cl{c}, coarse_file); end
    G(i, k) = 1;
end
if any(sum(G, 1) == 0), error('compare_runs:atlas', 'some regions of %s hold no region of %s', coarse_file, fine_file); end
end

function Sc = scouts(file)
if ~isfile(file), error('compare_runs:atlas', 'atlas file %s not found', file); end
x = load(file);
if isfield(x, 'Scouts'), Sc = x.Scouts;
elseif isfield(x, 'Atlas'), Sc = x.Atlas(1).Scouts;
else, error('compare_runs:atlas', '%s has no Scouts', file);
end
end

function Mc = coarse_maps(M, G)
% maps over the lower-triangle edges of the fine regions, averaged over the
% fine edges of each pair of coarse regions; unit norm
n = size(G, 1);  m = size(G, 2);
low = tril(true(n), -1);  lowc = tril(true(m), -1);
count = G' * (ones(n) - eye(n)) * G;
Mc = zeros(nnz(lowc), size(M, 2));
for k = 1:size(M, 2)
    X = zeros(n);  X(low) = M(:, k);  X = X + X';
    Y = (G' * X * G) ./ count;
    Mc(:, k) = Y(lowc);
end
Mc = Mc ./ max(vecnorm(Mc, 2, 1), realmin);
end

function [P, T] = match_maps(MA, MB, nameA, nameB, signed)
% B's states matched to A's on |cos| (signed: on cos); pairs P = [state of A, state of B]
C = MA' * MB;
if ~signed, C = abs(C); end
P = matchpairs(1 - C, 10);
P = sortrows(P, 1);
DA = MA - mean(MA, 2);  DB = MB - mean(MB, 2);
KA = size(MA, 2);
CAA = MA' * MA;  RAA = corr(DA);
if ~signed, CAA = abs(CAA); end
T = table();
for i = 1:size(P, 1)
    other = setdiff(1:KA, P(i, 1));
    cn = NaN;  rn = NaN;
    if ~isempty(other), cn = max(CAA(P(i, 1), other));  rn = max(RAA(P(i, 1), other)); end
    T = [T; table(string(nameA), string(nameB), P(i, 1), P(i, 2), C(P(i, 1), P(i, 2)), cn, ...
        corr(DA(:, P(i, 1)), DB(:, P(i, 2))), rn, 'VariableNames', {'run_A', 'run_B', 'state_A', 'state_B', ...
        'cos', 'cos_nearest_other_A', 'r_dev', 'r_dev_nearest_other_A'})]; %#ok<AGROW>
end
end

function j = pair_in_time(ca, cb, half)
% for each window centre ca of A, the window of B (centres cb, ascending)
% with the nearest centre; 0 when that window does not contain ca
j = zeros(size(ca));
if isempty(cb) || isempty(ca), return; end
if isscalar(cb), k = ones(size(ca)); else, k = interp1(cb, 1:numel(cb), ca, 'nearest', 'extrap'); end
ok = abs(cb(k) - ca) <= half + 1e-9;
j(ok) = k(ok);
end

function l = backfit(X, maps, signed)
% state of each window (rows of X): largest |cos| with the maps, or
% (signed: kmeans_correlation's rule) largest correlation, windows centred
X = double(X);
if signed, X = X - mean(X, 2); end
C = (X ./ vecnorm(X, 2, 2)) * maps;
if ~signed, C = abs(C); end
[~, l] = max(C, [], 2);
l = l';
end

function p = run_polarity(res, S)
% the clustering's polarity (clustering_method): 'ignore' or 'signed'
p = 'ignore';
try
    if isfield(res, 'clustering'), m = clustering_method(char(res.clustering), 'fast');
    else, m = clustering_method(S); end
    p = m.polarity;
catch
end
end

function c = coverage(labels, K)
c = cell2mat(cellfun(@(l) mean(l(:) == (1:K), 1), labels(:), 'UniformOutput', false));
end

function a = adjusted_rand(x, y)
% adjusted Rand index of two labelings of the same windows (k_stability's)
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
