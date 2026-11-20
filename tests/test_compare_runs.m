function tests = test_compare_runs
%TEST_COMPARE_RUNS Tests of tools/compare_runs (two runs' states: maps, moments, recordings).
%   From the pipeline folder:  results = runtests('tests/test_compare_runs.m')
%   Synthetic runs given to compare_runs already loaded (no stage 1 or 3
%   outputs needed).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'tools'), fullfile(root, '4- Analysis', 'fun'));
tc.TestData.tmp = tempname;
mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
rmdir(tc.TestData.tmp, 's');
end

function test_identical_runs(tc)
A = synthetic_run('A', 4, 3, 0.6, 0.3, 1);
T = compare_runs(A, setfield(A, 'name', 'B'), fullfile(tc.TestData.tmp, 'same')); %#ok<SFLD>
verifyEqual(tc, T.maps.state_B, T.maps.state_A);
verifyEqual(tc, T.maps.cos, ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(tc, T.maps.r_dev, ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(tc, T.windows.ari_time, 1, 'AbsTol', 1e-12);
verifyEqual(tc, T.windows.agree_time, 1);
verifyEqual(tc, T.windows.ari_backfit_A_maps, 1, 'AbsTol', 1e-12);     % windows made from the maps
verifyEqual(tc, T.coverage.r_recordings, ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(tc, T.windows.recordings, 4);
verifyFalse(tc, any(T.maps.centred));                  % maps as they are
verifyTrue(tc, all(ismember(["maps.csv", "windows.csv", "coverage.csv", "reliability.csv", "summary.txt"], ...
    string({dir(fullfile(tc.TestData.tmp, 'same')).name}))));
end

function test_states_numbered_differently(tc)
A = synthetic_run('A', 4, 3, 0.6, 0.3, 2);
order = [3 1 2];                                       % B's state k is A's state order(k)
B = A;  B.name = 'B';
B.maps = A.maps(:, order);
[~, inv] = sort(order);
B.labels = cellfun(@(l) inv(l), A.labels, 'UniformOutput', false);
B.subs = flipud(A.subs);                               % recordings paired by name, not order
for f = {'labels', 'centre', 'conn', 'X'}, B.(f{1}) = flipud(B.(f{1})); end
B.half = flipud(B.half);
T = compare_runs(A, B, fullfile(tc.TestData.tmp, 'order'));
verifyEqual(tc, T.maps.state_B(T.maps.state_A), inv(:));
verifyEqual(tc, T.windows.agree_time, 1);
verifyEqual(tc, T.coverage.r_recordings, ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(tc, T.matching, 'maps');
end

function test_centred_maps_of_one_run(tc)
% B: the same partition, its maps centred over the edges and of unit norm
% (as kmeans_correlation's): the raw maps' |cos| is near 0 (positive maps
% with a common pattern against centred ones), so both are centred before
% matching, and the matched maps then correlate perfectly
A = synthetic_run('A', 4, 3, 0.6, 0.3, 5);
B = A;  B.name = 'B';
order = [2 3 1];
Mc = A.maps - mean(A.maps, 1);
B.maps = Mc(:, order) ./ vecnorm(Mc(:, order), 2, 1);
[~, inv] = sort(order);
B.labels = cellfun(@(l) inv(l), A.labels, 'UniformOutput', false);
raw = abs(A.maps' * B.maps);
verifyLessThan(tc, max(raw(:)), 0.5);                  % what the raw maps' cos would give
T = compare_runs(A, B, fullfile(tc.TestData.tmp, 'centred'));
verifyEqual(tc, T.maps.state_B(T.maps.state_A), inv(:));
verifyEqual(tc, T.maps.cos, ones(3, 1), 'AbsTol', 1e-12);
verifyTrue(tc, all(T.maps.centred));
verifyEqual(tc, T.windows.agree_time, 1);
T2 = compare_runs(B, A, fullfile(tc.TestData.tmp, 'centred2'));   % either way round
verifyEqual(tc, T2.maps.cos, ones(3, 1), 'AbsTol', 1e-12);
verifyTrue(tc, all(T2.maps.centred));
end

function test_windows_of_another_length_paired_in_time(tc)
% B: 2 s windows every 1 s, each labelled with the A window at its centre;
% every A window is paired with the B window holding its centre
A = synthetic_run('A', 3, 3, 0.6, 0.3, 3);
B = A;  B.name = 'B';
for i = 1:3
    cb = 1:1:floor(A.centre{i}(end));
    [~, k] = min(abs(A.centre{i}(:) - cb), [], 1);
    B.centre{i} = cb;
    B.labels{i} = A.labels{i}(k);
    B.conn{i} = A.conn{i}(k);
    B.X{i} = A.X{i}(k, :);
end
B.half = ones(3, 1);
T = compare_runs(A, B, fullfile(tc.TestData.tmp, 'length'));
na = sum(cellfun(@(c) nnz(c >= 0 & c <= c(end)), A.centre));
verifyLessThanOrEqual(tc, T.windows.windows_paired, na);
verifyGreaterThan(tc, T.windows.windows_paired, 0.95 * na);  % all but the edges past B's last window
verifyEqual(tc, T.maps.r_dev, ones(3, 1), 'AbsTol', 1e-12);
verifyLessThan(tc, T.windows.ari_time, 1);              % B's labels hold for 1 s, A's change every 0.3 s
verifyGreaterThan(tc, T.windows.ari_time, 0.2);
end

function test_coarser_atlas(tc)
% 6 regions merged into 3: the fine maps, averaged over the coarse regions,
% equal coarse maps made the same way; backfit skipped (other regions)
fine = fullfile(tc.TestData.tmp, 'fine.mat');  coarse = fullfile(tc.TestData.tmp, 'coarse.mat');
lab6 = {'a L', 'b L', 'c L', 'a R', 'b R', 'c R'};  lab3 = {'ab L', 'c L', 'abc R'};
Scouts = struct('Label', lab6, 'Vertices', {1:10, 11:20, 21:30, 31:40, 41:50, 51:60});  save(fine, 'Scouts');
Scouts = struct('Label', lab3, 'Vertices', {1:20, 21:30, 31:60});  save(coarse, 'Scouts');
A = synthetic_run('A', 3, 3, 0.6, 0.3, 4, 6);
A.roi = lab6;  A.atlas_file = fine;
G = [1 0 0; 1 0 0; 0 1 0; 0 0 1; 0 0 1; 0 0 1];
B = A;  B.name = 'B';  B.roi = lab3;  B.atlas_file = coarse;
B.maps = coarse_of(A.maps, G);
B.X = cellfun(@(x) zeros(size(x, 1), 3), A.X, 'UniformOutput', false);
T = compare_runs(A, B, fullfile(tc.TestData.tmp, 'coarse'));
verifyEqual(tc, T.matching, 'maps');
verifyEqual(tc, T.maps.state_B, T.maps.state_A);
verifyEqual(tc, T.maps.cos, ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(tc, T.maps.r_dev, ones(3, 1), 'AbsTol', 1e-12);
verifyTrue(tc, isnan(T.windows.ari_backfit_A_maps));
T2 = compare_runs(B, A, fullfile(tc.TestData.tmp, 'coarse2'));      % either order
verifyEqual(tc, T2.maps.cos, ones(3, 1), 'AbsTol', 1e-12);
verifyFalse(tc, any(T.maps.centred | T2.maps.centred));
Ac = A;  Ac.maps = centre_unit(A.maps);                % both runs centred (kmeans_correlation): the fine
Bc = B;  Bc.maps = centre_unit(coarse_of(Ac.maps, G)); % maps averaged over the coarse regions are not,
verifyGreaterThan(tc, max(abs(mean(coarse_of(Ac.maps, G), 1))), 1e-3);   % so both are centred again
for T4 = [compare_runs(Ac, Bc, fullfile(tc.TestData.tmp, 'coarse_centred')), ...
        compare_runs(Bc, Ac, fullfile(tc.TestData.tmp, 'coarse_centred2'))]
    verifyEqual(tc, T4.maps.cos, ones(3, 1), 'AbsTol', 1e-12);
    verifyTrue(tc, all(T4.maps.centred));
end
Scouts = struct('Label', lab3, 'Vertices', {[1:15, 21:25], [16:20, 26:30], 31:60});  save(coarse, 'Scouts');
T3 = compare_runs(A, B, fullfile(tc.TestData.tmp, 'nomap'));        % regions straddle: maps not compared
verifyEqual(tc, T3.matching, 'windows');
verifyEqual(tc, height(T3.maps), 0);
verifyEqual(tc, T3.windows.agree_time, 1);
end

function test_no_recording_in_common(tc)
% two subsets (other recordings, same maps, states numbered differently):
% maps and backfit compared, coverage means over each run's own recordings,
% nothing paired in time
A = synthetic_run('A', 4, 3, 0.6, 0.3, 5);
B = synthetic_run('B', 3, 3, 0.6, 0.3, 6);
order = [2 3 1];                                       % B's state k is A's state order(k)
[~, inv] = sort(order);
B.maps = A.maps(:, order);
for i = 1:numel(B.labels)
    l = B.labels{i};                                   % B's windows from A's maps, then B's numbering
    B.X{i} = single(A.maps(:, l)' + 0.001 * randn(RandStream('mt19937ar', 'Seed', 10 + i), numel(l), size(A.maps, 1)));
    B.conn{i} = mean(B.X{i}, 2);
    B.labels{i} = inv(l);
end
B.subs = compose("other%02d", (1:3)');
out = fullfile(tc.TestData.tmp, 'subsets');
T = compare_runs(A, B, out);
verifyEqual(tc, T.matching, 'maps');
verifyEqual(tc, T.maps.state_B(T.maps.state_A), inv(:));
verifyEqual(tc, T.maps.r_dev, ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(tc, T.windows.recordings, 0);
verifyEqual(tc, T.windows.windows_paired, 0);
verifyTrue(tc, isnan(T.windows.ari_time) && isnan(T.windows.agree_time));
verifyEqual(tc, T.windows.ari_backfit_A_maps, 1, 'AbsTol', 1e-12);
verifyTrue(tc, all(isnan(T.coverage.r_recordings)));
cA = cellfun(@(l) mean(l(:) == (1:3), 1), A.labels, 'UniformOutput', false);
cB = cellfun(@(l) mean(l(:) == (1:3), 1), B.labels, 'UniformOutput', false);
cA = mean(cell2mat(cA), 1);  cB = mean(cell2mat(cB), 1);
verifyEqual(tc, T.coverage.coverage_A, cA(T.coverage.state_A)', 'AbsTol', 1e-12);
verifyEqual(tc, T.coverage.coverage_B, cB(T.coverage.state_B)', 'AbsTol', 1e-12);
verifyEqual(tc, unique(T.reliability.run), ["A"; "B"]);
verifyTrue(tc, contains(fileread(fullfile(out, 'summary.txt')), 'No recording in common'));
end

function test_nothing_to_match_the_states_on(tc)
% regions with no atlas to relate them and no recording in common: an error
A = synthetic_run('A', 3, 3, 0.6, 0.3, 7);
B = A;  B.name = 'B';
B.roi = compose('s%d', 1:numel(A.roi));
B.subs = compose("other%02d", (1:3)');
verifyError(tc, @() compare_runs(A, B, fullfile(tc.TestData.tmp, 'nothing')), 'compare_runs:match');
end

function test_signed_runs_keep_opposite_states_apart(tc)
% a signed clustering (kmeans_correlation): states 1 and 2 opposite.
% Matched and backfitted on the signed correlation, two identical runs agree
% fully; on |cos| (polarity ignored) the windows of state 2 would go to
% state 1. A state left empty (an all-zero map) gives cos 0, not NaN
rs = RandStream('mt19937ar', 'Seed', 7);
ne = 28;  m1 = randn(rs, ne, 1);  m2 = -m1;  m3 = randn(rs, ne, 1);
M = centre_unit([m1 m2 m3]);
A = struct('name', 'A', 'K', 3, 'maps', M, 'measure', 'aec_orth', 'atlas_file', '', 'signed', true);
A.roi = compose('r%d', 1:8);  A.subs = compose("rec%02d", (1:3)');
[A.labels, A.centre, A.conn, A.X] = deal(cell(3, 1));  A.half = repmat(0.3, 3, 1);
for i = 1:3
    l = repelem(randperm(rs, 3), 20);  c = 0.3 + 0.3 * (0:numel(l) - 1);
    X = M(:, l)' + 0.02 * randn(rs, numel(l), ne);
    A.labels{i} = l;  A.centre{i} = c;  A.X{i} = single(X);  A.conn{i} = mean(X, 2);
end
B = A;  B.name = 'B';
T = compare_runs(A, B, fullfile(tc.TestData.tmp, 'signed'));
verifyEqual(tc, T.maps.state_B, T.maps.state_A);
verifyEqual(tc, T.maps.cos, ones(3, 1), 'AbsTol', 1e-12);
verifyEqual(tc, T.windows.ari_backfit_A_maps, 1, 'AbsTol', 1e-12);
A.signed = false;  B.signed = false;                   % polarity ignored: states 1 and 2 confused
T0 = compare_runs(A, B, fullfile(tc.TestData.tmp, 'signed_ignored'));
verifyLessThan(tc, T0.windows.ari_backfit_A_maps, 0.9);
E = A;  E.maps(:, 3) = 0;  E.name = 'E';               % state 3 left empty
E.labels = cellfun(@(l) min(l, 2), A.labels, 'UniformOutput', false);
E.signed = true;  A.signed = true;
T2 = compare_runs(A, E, fullfile(tc.TestData.tmp, 'empty'));
verifyFalse(tc, any(isnan(T2.maps.cos)));
end

function R = synthetic_run(name, nrec, K, win, step, seed, nreg)
% recordings of 60 s: windows of win s every step s, labels in runs of a
% few windows, each window a noisy copy of its state's map (regions nreg)
if nargin < 7, nreg = 8; end
rs = RandStream('mt19937ar', 'Seed', seed);
ne = nreg * (nreg - 1) / 2;
M = abs(randn(rs, ne, K)) + 2;                          % positive maps with a common pattern
M = M ./ vecnorm(M, 2, 1);
R = struct('name', name, 'K', K, 'maps', M, 'measure', 'wpli', 'atlas_file', '');
R.roi = compose('r%d', 1:nreg);
R.subs = compose("rec%02d", (1:nrec)');
[R.labels, R.centre, R.conn, R.X] = deal(cell(nrec, 1));
R.half = repmat(win / 2, nrec, 1);
for i = 1:nrec
    c = win / 2:step:60 - win / 2;
    n = numel(c);
    l = zeros(1, n);  t = 1;
    while t <= n
        len = randi(rs, [2 6]);
        l(t:min(n, t + len - 1)) = randi(rs, K);
        t = t + len;
    end
    X = M(:, l)' + 0.001 * randn(rs, n, ne);
    R.labels{i} = l;  R.centre{i} = c;  R.X{i} = single(X);  R.conn{i} = mean(X, 2);
end
end

function Mc = coarse_of(M, G)
n = size(G, 1);  m = size(G, 2);
low = tril(true(n), -1);  lowc = tril(true(m), -1);
count = G' * (ones(n) - eye(n)) * G;
Mc = zeros(nnz(lowc), size(M, 2));
for k = 1:size(M, 2)
    X = zeros(n);  X(low) = M(:, k);  X = X + X';
    Y = (G' * X * G) ./ count;
    Mc(:, k) = Y(lowc);
end
Mc = Mc ./ vecnorm(Mc, 2, 1);
end

function M = centre_unit(M)
M = M - mean(M, 1);
M = M ./ vecnorm(M, 2, 1);
end
