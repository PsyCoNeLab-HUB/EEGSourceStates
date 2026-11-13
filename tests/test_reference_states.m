function tests = test_reference_states
%TEST_REFERENCE_STATES The state features and smoothing of stage 3 against Poulsen's Microstate EEGlab toolbox.
%   From the pipeline folder:  results = runtests('tests/test_reference_states.m')
%   Reference: Microstate EEGlab toolbox (Poulsen et al. 2018, bioRxiv
%   289850; github.com/atpoulsen/Microstate-EEGlab-toolbox, commit a46ddd9,
%   folder MST1.0, "the newest stable version", whose modkmeans is the
%   pipeline's), looked for in <toolboxes>/GitHub resources; a
%   test whose reference is missing is skipped (Incomplete), not failed.
%   - extract_microstates (every segment counted) equals MicroStats:
%     coverage, occurrence per second, mean duration, and the GEV in the
%     correlation geometry (clustering kmeans_correlation);
%   - extract_microfeatures (complete segments only: the first and last are
%     cut by the recording's edges) equals MicroStats on the recording
%     without them for duration and occurrence, and on the whole recording
%     for coverage, GEV, transition probabilities between segments, and the
%     mean GFP (ours the SD over the edges normalised by N, Lehmann's GFP;
%     MicroStats by N - 1);
%   - with the modkmeans geometry (uncentred cosine, energy weights) the
%     total explained variance equals the R2 that the toolbox's modkmeans
%     reports for its own maps and labels;
%   - MicroSmoothConn equals MicroSmooth 'reject segments' wherever
%     MicroSmooth's rule is unambiguous (two states, every short segment
%     between two long ones). MicroSmoothConn departs from it on purpose
%     elsewhere (order-independent, a short segment split
%     between its two neighbours instead of moved to the "next best" state).
%   And the surrogate of the state null test and of surrogate_variability:
%   - phase_randomise equals ROInets' generate_phase_surrogates with
%     preserve_correlation (OHBA MEG-ROI-nets, Colclough et al. 2015; as
%     used in var-EEG-FC, Allouch et al. 2023, <toolboxes>/GitHub resources) for the
%     same random numbers, with an odd and an even number of samples.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.S = setup_toolboxes(dev_settings());
end

function test_features_equal_microstats(tc)
use_poulsen(tc);
rs = RandStream('mrg32k3a', 'Seed', 31);
n = 7;  K = 3;  dt = 0.25;
lab = run_sequence(rs, K, 60, 8);
[W, maps, X, M] = windows(rs, n, K, lab);
P = MicroStats(X, M, lab, 1, 1 / dt);                       % fs = 1 / window step
method = clustering_method('kmeans_correlation');          % the GEV of MicroStats: centred correlation
E = extract_microstates(struct('cCAT', K, 'deltat', dt, 'state_maps', maps, 'method', method), ...
    {zeros(K, numel(lab))}, {lab}, {W}, 1);
verifyEqual(tc, cellfun(@(c) c(1), E.fraction_covtime), P.Coverage, 'AbsTol', 1e-12);
verifyEqual(tc, cellfun(@(c) c(1), E.freq_occurence), P.Occurence, 'RelTol', 1e-12);
verifyEqual(tc, cellfun(@(c) c(1), E.avg_lifespan), P.Duration / 1000, 'RelTol', 1e-12);   % MicroStats in ms
verifyEqual(tc, cellfun(@(c) c(1), E.GEV), P.GEV, 'AbsTol', 1e-12);
F = extract_microfeatures(struct('cCAT', K, 'deltat', dt, 'method', method), {lab}, maps, {W}, 1);
verifyEqual(tc, F.Coverage{1}, 100 * P.Coverage, 'AbsTol', 1e-10);
verifyEqual(tc, F.IndGEV{1}, P.GEV, 'AbsTol', 1e-12);
verifyEqual(tc, F.OrgTM{1} ./ sum(F.OrgTM{1}, 2), P.TP, 'AbsTol', 1e-12);
C = size(X, 1);
verifyEqual(tc, F.MeanGFP{1}, P.Gfp * sqrt((C - 1) / C), 'RelTol', 1e-12);
change = [true, diff(lab) ~= 0];
starts = find(change);
inner = starts(2):starts(end) - 1;                          % without the first and the last segment
Pi = MicroStats(X(:, inner), M, lab(inner), 1, 1 / dt);
verifyEqual(tc, F.MeanDuration{1}, Pi.Duration / 1000, 'RelTol', 1e-12);
verifyEqual(tc, F.MeanOccurrence{1}, Pi.Occurence, 'RelTol', 1e-12);
end

function test_modkmeans_explained_variance_equals_r2(tc)
use_poulsen(tc);                                            % its modkmeans ahead of any other copy on the path
rs = RandStream('mrg32k3a', 'Seed', 32);
p = 45;  n = 400;  K = 3;
B = rand(rs, p, K);
X = abs(B(:, randi(rs, K, 1, n)) + 0.4 * randn(rs, p, n));   % positive, uncentred, as connectivity
rng(4, 'twister');
[A, L, Res] = modkmeans(X, K, struct('reps', 3, 'max_iterations', 10000, 'thresh', 1e-12, 'verbose', 0));
g = explained_variance(A, X, L, clustering_method('modkmeans'));
verifyEqual(tc, sum(g), Res.R2, 'AbsTol', 1e-9);
end

function test_smoothing_equals_microsmooth_where_unambiguous(tc)
use_poulsen(tc);
rs = RandStream('mrg32k3a', 'Seed', 33);
n = 8;  K = 2;  min_time = 3;  G = 20;
% groups of three segments, long - short - long, the short one of the other
% state; consecutive groups of alternating states; a short segment at each
% edge: every short segment lies between long ones (or at an edge, next to
% one), so "the next best state" of MicroSmooth is its neighbours' state
Lg = 6 + randi(rs, 5, 2, G);  Sg = randi(rs, min_time, 1, G);
outer = 1 + mod(0:G - 1, 2);  inner = 3 - outer;
e = randi(rs, min_time, 1, 2);
len = [e(1), reshape([Lg(1, :); Sg; Lg(2, :)], 1, []), e(2)];
st = [3 - outer(1), reshape([outer; inner; outer], 1, []), 3 - outer(end)];
lab = repelem(st, len);
expected = repelem(outer, sum([Lg; Sg], 1) + [e(1), zeros(1, G - 2), e(2)]);
low = find(tril(true(n), -1));
Mv = randn(rs, numel(low), K);  Mv = Mv - mean(Mv, 1);      % centred maps: the cosine of MicroSmoothConn is the correlation of MicroSmooth
Xv = Mv(:, lab) + 0.3 * randn(rs, numel(low), numel(lab));  Xv = Xv - mean(Xv, 1);
W = zeros(n, n, numel(lab));  maps = zeros(n, n, K);
for t = 1:numel(lab), W(:, :, t) = to_matrix(Xv(:, t), n, low); end
for k = 1:K, maps(:, :, k) = to_matrix(Mv(:, k), n, low); end
Lp = MicroSmooth(Xv, Mv, 'reject segments', struct('minTime', min_time, 'polarity', 0));
Lo = MicroSmoothConn({W}, maps, 'reject segments', struct('minTime', min_time), 1);
verifyEqual(tc, Lp, expected);
verifyEqual(tc, Lo{1}(:)', expected);
end

function test_phase_randomise_equals_roinets(tc)
ref = roinets_surrogates(tc);
X = randn(RandStream('mrg32k3a', 'Seed', 34), 5, 301);
s0 = rng;  tc.addTeardown(@rng, s0);
for n = [301, 300]                                          % with and without a Nyquist term
    Y = phase_randomise(X(:, 1:n), RandStream('twister', 'Seed', 9));
    rng(9, 'twister');                                      % the same numbers, drawn by ROInets from the global stream
    Z = ref(X(:, 1:n)', true)';
    verifyLessThan(tc, max(abs(imag(Z(:)))), 1e-12);
    verifyEqual(tc, Y, real(Z), 'AbsTol', 1e-12);
end
end

function f = roinets_surrogates(tc)
% ROInets' generate_phase_surrogates, copied to a temporary package so that
% its folder's other files do not shadow the pipeline's
src = '';
base = fullfile(tc.TestData.S.toolboxes, 'GitHub resources');
d = dir(fullfile(base, '**', '+ROInets', 'generate_phase_surrogates.m'));
if ~isempty(d), src = fullfile(d(1).folder, d(1).name); end
assumeNotEmpty(tc, src, 'ROInets generate_phase_surrogates not found: reference check skipped');
t = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
mkdir(fullfile(t.Folder, '+roinets_reference'));
copyfile(src, fullfile(t.Folder, '+roinets_reference'));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(t.Folder));
f = @roinets_reference.generate_phase_surrogates;
end

function use_poulsen(tc)
% Poulsen's toolbox ahead on the path for this test
folder = '';
base = fullfile(tc.TestData.S.toolboxes, 'GitHub resources', 'Microstate-EEGlab-toolbox-master');
if isfolder(base)
    d = dir(fullfile(base, '**', 'MicroStats.m'));
    d = d(endsWith({d.folder}, 'MST1.0'));
    if ~isempty(d), folder = d(1).folder; end
end
assumeNotEmpty(tc, folder, 'Microstate EEGlab toolbox (Poulsen) not found: reference check skipped');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
end

function lab = run_sequence(rs, K, n_seg, max_len)
% n_seg segments of 1 .. max_len windows, consecutive segments of different states
s = zeros(1, n_seg);  s(1) = randi(rs, K);
for i = 2:n_seg
    o = setdiff(1:K, s(i - 1));
    s(i) = o(randi(rs, K - 1));
end
lab = repelem(s, randi(rs, max_len, 1, n_seg));
end

function [W, maps, X, M] = windows(rs, n, K, lab)
% windows of connectivity: the state's map, scaled, plus noise; X and M the
% lower-triangle edges (as stage 3 takes them)
low = find(tril(true(n), -1));
M = rand(rs, numel(low), K);
X = M(:, lab) .* (1 + rand(rs, 1, numel(lab))) + 0.2 * rand(rs, numel(low), numel(lab));
W = zeros(n, n, numel(lab));  maps = zeros(n, n, K);
for t = 1:numel(lab), W(:, :, t) = to_matrix(X(:, t), n, low); end
for k = 1:K, maps(:, :, k) = to_matrix(M(:, k), n, low); end
end

function A = to_matrix(v, n, low)
A = zeros(n);  A(low) = v;  A = A + A';
end
