function tests = test_sequence_features
%TEST_SEQUENCE_FEATURES Markov and information features of the state sequences (sequence_measures, extract_sequence_features).
%   tests/data/sequence_reference.json holds 7 synthetic sequences of known
%   structure (first order, second-order switches, an irreversible cycle,
%   two halves with other transitions, pieces with a cut, long runs, 5
%   states) and, for each, reference values computed in Python from von
%   Wegner's definitions (every measure) and the p of
%   the first-order Markov, symmetry and conditional homogeneity
%   tests of von Wegner's eeg_microstates (commit 0cca43f) and mstsa (commit
%   4b45c7a), with their nominal degrees of freedom.
%   Here memory and nonstationarity subtract their surrogates' mean G, and
%   the detailed balance has the df of its cycles (test_null_effect_sizes);
%   switch entropy and returns are bias-corrected (the plug-in values are
%   those compared with the reference; test_bias_corrections), and smoothed
%   labels have a floor to their runs (test_smoothed_labels_floor).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, '3- Dynamic connectivity', 'fun', 'Backfitting')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
R = jsondecode(fileread(fullfile(root, 'tests', 'data', 'sequence_reference.json')));
tc.TestData.cases = R.cases;
end

function segs = pieces_of(c)
% the case's pieces as 1-based row vectors
p = c.pieces;
if isnumeric(p), p = num2cell(p, 2); end
segs = cellfun(@(x) double(x(:)') + 1, p(:)', 'UniformOutput', false);
end

function M = measures(c)
M = sequence_measures(pieces_of(c), c.K, struct('n_surr', 200, 'stream', RandStream('mt19937ar', 'Seed', 1)));
end

function test_equals_python_reference(tc)
for i = 1:numel(tc.TestData.cases)
    c = tc.TestData.cases(i);
    if iscell(tc.TestData.cases), c = tc.TestData.cases{i}; end
    M = measures(c);
    msg = c.name;
    verifyEqual(tc, [M.n_windows, M.n_symbols], [c.n_windows, c.n_switches], msg);   % its n: symbols
    nj = sum(cellfun(@(s) numel(s) >= 2 && any(diff(s)), pieces_of(c)));            % pieces with a switch
    verifyEqual(tc, M.n_switches, M.n_symbols - nj, [msg ' switches']);
    for f = {'memory', 'irreversibility', 'nonstationarity'}
        verifyEqual(tc, M.([f{1} '_G']), c.([f{1} '_G']), 'RelTol', 1e-10, 'AbsTol', 1e-9, [msg ' ' f{1}]);
    end
    verifyEqual(tc, [M.memory_df, M.nonstationarity_df], [c.memory_df, c.nonstationarity_df], [msg ' df']);
    % detailed balance: the Python reference counts the pairs seen, here their cycles (pairs - states + parts)
    A = false(c.K);
    for s = pieces_of(c)
        j = s{1}([true, diff(s{1}) ~= 0]);
        if numel(s{1}) < 2, continue; end
        A(sub2ind([c.K, c.K], j(1:end - 1), j(2:end))) = true;
    end
    A = A | A';
    verifyEqual(tc, nnz(A) / 2, c.irreversibility_df, [msg ' pairs']);
    verifyEqual(tc, M.irreversibility_df, nnz(A) / 2 - c.K + max(conncomp(graph(A))), [msg ' cycles']);
    for f = {'return_obs', 'return_exp', 'coverage_entropy'}
        verifyEqual(tc, M.(f{1}), c.(f{1}), 'AbsTol', 1e-12, [msg ' ' f{1}]);
    end
    verifyEqual(tc, [M.return_log2_plugin, M.switch_entropy_plugin], [c.return_log2, c.switch_entropy], ...
        'AbsTol', 1e-12, [msg ' returns, entropy (plug-in)']);
    verifyEqual(tc, M.dwell_cov_ratio_plugin, (c.dwell_cov ./ c.dwell_cov_geom)', 'AbsTol', 1e-12, [msg ' dwell']);
    verifyEqual(tc, M.memory, (c.memory_G - M.memory_G0) / (2 * c.n_switches), 'AbsTol', 1e-12);
    verifyGreaterThan(tc, M.irreversibility_df, 0, msg);
    verifyEqual(tc, M.irreversibility, (c.irreversibility_G - M.irreversibility_df) / (2 * c.n_switches), ...
        'AbsTol', 1e-12);
    verifyEqual(tc, M.nonstationarity, (c.nonstationarity_G - M.nonstationarity_G0) / (2 * c.n_windows), ...
        'AbsTol', 1e-12);
    if c.syntax_feasible
        verifyEqual(tc, M.syntax_G, c.syntax_G, 'RelTol', 1e-10, [msg ' syntax G']);
        se = 4 * sqrt(2 * (1 + c.syntax_z ^ 2 / 2) / 200);     % two estimates of 200 surrogates each
        verifyLessThan(tc, abs(M.syntax_z - c.syntax_z), se, [msg ' syntax z']);
    else
        verifyTrue(tc, isnan(M.syntax_z) && isnan(M.syntax_G), [msg ' syntax not computable']);
    end
end
end

function test_equals_von_wegner(tc)
% eeg_microstates and mstsa: the same G statistics (their p with the nominal df)
n_checked = 0;
for i = 1:numel(tc.TestData.cases)
    c = tc.TestData.cases(i);
    if iscell(tc.TestData.cases), c = tc.TestData.cases{i}; end
    if ~isfield(c, 'vw_markov1_p') || isempty(c.vw_markov1_p), continue; end
    K = c.K;
    M = measures(c);
    p1 = chi2cdf(M.memory_G, K * (K - 1) ^ 2, 'upper');
    verifyEqual(tc, p1, c.vw_markov1_p, 'RelTol', 1e-8, [c.name ' Markov, eeg_microstates']);
    verifyEqual(tc, p1, c.mt_markov1_p, 'RelTol', 1e-8, [c.name ' Markov, mstsa']);
    ph = chi2cdf(M.nonstationarity_G, 9 * (K - 1) * K, 'upper');   % 10 blocks
    verifyEqual(tc, mod(c.n_windows, 10), 0);                    % the same blocks as theirs
    verifyEqual(tc, ph, c.vw_homogeneity_p, 'RelTol', 1e-8, [c.name ' homogeneity, eeg_microstates']);
    verifyEqual(tc, ph, c.mt_homogeneity_p, 'RelTol', 1e-8, [c.name ' homogeneity, mstsa']);
    if c.all_pairs_both_ways                                     % theirs leaves out one-way pairs
        ps = chi2cdf(M.irreversibility_G, K * (K - 1) / 2, 'upper');
        verifyEqual(tc, ps, c.vw_symmetry_p, 'RelTol', 1e-8, [c.name ' symmetry, eeg_microstates']);
        verifyEqual(tc, ps, c.mt_symmetry_p, 'RelTol', 1e-8, [c.name ' symmetry, mstsa']);
    end
    n_checked = n_checked + 1;
end
verifyGreaterThanOrEqual(tc, n_checked, 5);
end

function test_planted_structure(tc)
% each measure finds the structure planted in its case and stays near 0 in a first-order chain
C = tc.TestData.cases;
if ~iscell(C), C = num2cell(C); end
by = @(n) C{cellfun(@(c) strcmp(c.name, n), C)};
first = measures(by('first_order_K3'));
second = measures(by('second_order_K4'));
cycle = measures(by('cycle_K3'));
nonst = measures(by('nonstationary_K3'));
long = measures(by('long_runs_K3'));
verifyLessThan(tc, abs([first.memory, first.irreversibility, first.nonstationarity]), 0.01);
verifyLessThan(tc, abs(first.syntax_z), 3);
verifyGreaterThan(tc, second.memory, 0.1);                   % the state before the current one matters
verifyGreaterThan(tc, second.return_log2, 0.5);              % returns A->B->A planted
verifyLessThan(tc, abs(first.return_log2), 0.1);
verifyGreaterThan(tc, second.syntax_z, 10);
verifyGreaterThan(tc, cycle.irreversibility, 0.1);           % A->B->C preferred to C->B->A
verifyLessThan(tc, abs(cycle.memory), 0.01);
verifyGreaterThan(tc, nonst.nonstationarity, 10 * abs(first.nonstationarity));
verifyGreaterThan(tc, nonst.nonstationarity, 0.02);
verifyTrue(tc, isnan(long.syntax_z));                        % 74 switches: fewer than 10 per 3-word
verifyLessThan(tc, abs(first.dwell_cov_ratio - 1), 0.15);    % geometric dwell times: about 1
end

function test_null_effect_sizes(tc)
% reversible first-order chains (3 states, 990 windows) from fast to slow switching: memory,
% irreversibility and nonstationarity near 0 at every rate, and their tests at about 5%
% (with K(K-1)/2 df the detailed balance rejected under 1% and its effect size fell with the
% switches; G - df of the homogeneity test rose to 0.8 SD with 70 switches)
rng(21);
stays = [0.6 0.85 0.93];  R = 60;
E = nan(R, 3, numel(stays));  P = E;
for k = 1:numel(stays)
    for r = 1:R
        W = rand(3);  W = W + W';  W(1:4:end) = 0;
        T = W ./ sum(W, 2) * (1 - stays(k));  T(1:4:end) = stays(k);
        x = zeros(1, 990);  x(1) = randi(3);  cT = cumsum(T, 2);
        for t = 2:990, x(t) = find(rand < cT(x(t - 1), :), 1); end
        M = sequence_measures({x}, 3, struct('n_surr', 100, 'stream', RandStream('mt19937ar', 'Seed', 100 * k + r)));
        E(r, :, k) = [M.memory, M.irreversibility, M.nonstationarity];
        P(r, :, k) = [M.memory_p, M.irreversibility_p, M.nonstationarity_p];
    end
end
se = std(E, 0, 1) / sqrt(R);
verifyLessThan(tc, abs(mean(E, 1)), 4 * se);                 % no bias at any switching rate
p = reshape(P, [], 3);
verifyLessThan(tc, mean(p <= 0.05), 0.11);
verifyGreaterThan(tc, mean(p(:, 2) <= 0.05), 0.015);        % the detailed balance is not conservative
end

function test_syntax_calibration(tc)
% first-order Markov switches (3 states, 600 switches): the syntax z near N(0, 1), p <= 0.05 near 5%
rng(4);
n = 150;  z = nan(n, 1);  p = nan(n, 1);
T = [0 0.6 0.4; 0.3 0 0.7; 0.5 0.5 0];
for i = 1:n
    x = zeros(1, 600);  x(1) = 1;
    for t = 2:600, x(t) = find(rand < cumsum(T(x(t - 1), :)), 1); end
    M = sequence_measures({x}, 3, struct('n_surr', 100, 'stream', RandStream('mt19937ar', 'Seed', i)));
    z(i) = M.syntax_z;  p(i) = M.syntax_p;
end
verifyLessThan(tc, abs(mean(z)), 0.3);
verifyGreaterThan(tc, std(z), 0.7);  verifyLessThan(tc, std(z), 1.3);
verifyLessThan(tc, mean(p <= 0.05), 0.11);
end

function test_pieces_and_cuts(tc)
% no transition across a cut: two pieces equal one sequence without the switch between them
a = [1 1 2 2 3 3 1 1 2 2 3 3 2 2 1 1];  b = [1 1 3 3 2 2 1 1 3 3 2 2];
M2 = sequence_measures({a, b}, 3, struct('n_surr', 10));
Mj = sequence_measures({[a, b]}, 3, struct('n_surr', 10));
verifyEqual(tc, M2.n_symbols, Mj.n_symbols + 1);             % the run of 1 across the cut: two runs
verifyEqual(tc, M2.n_switches, Mj.n_switches);               % and no switch
b = [3 3 1 1 2 2 1 1 3 3 2 2];                               % joined: one more switch, 1 -> 3
M2 = sequence_measures({a, b}, 3, struct('n_surr', 10));
Mj = sequence_measures({[a, b]}, 3, struct('n_surr', 10));
verifyEqual(tc, M2.n_symbols, Mj.n_symbols);
verifyEqual(tc, M2.n_switches, Mj.n_switches - 1);           % 1 -> 3 at the cut is not a switch
verifyNotEqual(tc, M2.irreversibility_G, Mj.irreversibility_G);
M1 = sequence_measures({a, 2}, 3, struct('n_surr', 10));      % a piece of one window: dropped
verifyEqual(tc, M1.n_windows, numel(a));
end

function test_extract_sequence_features(tc)
% the common length, NaN for a shorter recording, the seed from the ID (not the order), the note
rng(7);
lab = arrayfun(@(n) randi(3, 1, n), [500 450 300], 'UniformOutput', false);
lab = cellfun(@(x) repelem(x, 1 + mod(1:numel(x), 3)), lab, 'UniformOutput', false);   % runs of 1-3 windows
ids = {'sub-01', 'sub-02', 'sub-03'};
pcs = cellfun(@(x) [ones(1, 200), 2 * ones(1, numel(x) - 200)], lab, 'UniformOutput', false);
opt = struct('cCAT', 3, 'pieces', {pcs}, 'ids', {ids}, 'seed', 5, 'n_windows', 600, 'n_surr', 50);
[F, note] = extract_sequence_features(opt, lab, 3);
verifyEqual(tc, [F.NWindows{:}], [600 600 600]);
opt2 = opt;  opt2.ids = ids([3 1 2]);  opt2.pieces = pcs([3 1 2]);
F2 = extract_sequence_features(opt2, lab([3 1 2]), 3);
verifyEqual(tc, F2.SyntaxZ{2}, F.SyntaxZ{1});                 % the same recording, another order
M = sequence_measures({lab{1}(1:200), lab{1}(201:600)}, 3, struct('n_surr', 50, 'stream', ...
    RandStream('mt19937ar', 'Seed', 0)));
verifyEqual(tc, [F.Irreversibility{1}, F.CoverageEntropy{1}], [M.irreversibility, M.coverage_entropy], ...
    'AbsTol', 1e-12);                                         % the first 600 windows, cut at 200
verifyEqual(tc, F.SwitchEntropy{1}, M.switch_entropy, 'AbsTol', 0.01);   % other surrogates
verifyEqual(tc, F.Memory{2}, F2.Memory{3});                  % surrogates seeded by the ID
opt.n_windows = 1500;
[F3, note3] = extract_sequence_features(opt, lab, 3);
verifyTrue(tc, all(isnan([F3.Memory{:}])));
verifySubstring(tc, note3, 'shorter than 1500 windows');
verifyEqual(tc, size(F.DwellCoVRatio{1}), [1 3]);
verifyTrue(tc, ischar(note));
opt.n_windows = 600;  opt.min_run = 2;                       % labels with a floor: no nonstationarity
[F4, note4] = extract_sequence_features(opt, lab, 3);
verifyTrue(tc, all(isnan([F4.NonStationarity{:}])));
verifyFalse(tc, any(isnan([F.NonStationarity{:}])));
verifySubstring(tc, note4, 'NonStationarity not computed');
verifyEqual(tc, F4.Memory{1}, F.Memory{1}, 'AbsTol', 0.02);  % the switches' measures still there
end

function test_degenerate_sequences(tc)
% no test without a degree of freedom: NaN, not G / (2 n)
M = sequence_measures({[1 1 2 2 3 3]}, 3, struct('n_surr', 20));      % pairs 1-2, 2-3: no cycle, no 2nd order
verifyEqual(tc, M.irreversibility_df, 0);
verifyTrue(tc, isnan(M.irreversibility) && isnan(M.irreversibility_p));
verifyEqual(tc, M.memory_df, 0);
verifyTrue(tc, isnan(M.memory) && isnan(M.memory_p));
verifyEqual(tc, M.n_switches, 2);
M = sequence_measures({[1 1 1 2 2 2]}, 3, struct('n_surr', 20));      % one switch: no three states
verifyTrue(tc, isnan(M.memory) && isnan(M.irreversibility) && isnan(M.switch_entropy) && isnan(M.return_log2));
rng(3);  x = repelem(repmat([1 2], 1, 150), randi(4, 1, 300));          % two states: always reversible
M = sequence_measures({x}, 2, struct('n_surr', 20));
verifyTrue(tc, isnan(M.irreversibility));
verifyFalse(tc, isnan(M.coverage_entropy));
end

function test_bias_corrections(tc)
% first-order switch chains with few (about 70) and many (about 620) switches: switch entropy at
% the chain's entropy rate and returns at 0 after the correction, at both rates; the plug-in
% entropy falls with the switches (0.966 bits with 73 switches, 3 states)
rng(11);
R = 80;
Ts = {[0 .5 .5; .5 0 .5; .5 .5 0], [0 .8 .2; .3 0 .7; .6 .4 0]};
for it = 1:numel(Ts)
    T = Ts{it};
    [v, ~] = eigs(T', 1);  p = v / sum(v);                   % stationary distribution of the switches
    L = T;  L(L > 0) = log2(L(L > 0));
    h = -sum(p .* sum(T .* L, 2));                           % the chain's entropy rate
    for mdw = [14 1.6]
        H = nan(R, 2);  Rt = nan(R, 1);
        for r = 1:R
            x = semi_markov(T, 990, 1, mdw - 1);
            M = sequence_measures({x}, 3, struct('n_surr', 100, 'stream', RandStream('mt19937ar', 'Seed', 1000 * it + r)));
            H(r, :) = [M.switch_entropy, M.switch_entropy_plugin];  Rt(r) = M.return_log2;
        end
        se = std(H(:, 1)) / sqrt(R);
        verifyLessThan(tc, abs(mean(H(:, 1)) - h), 4 * se + 0.003, sprintf('entropy, chain %d, dwell %g', it, mdw));
        verifyLessThan(tc, abs(mean(Rt, 'omitnan')), 4 * std(Rt, 'omitnan') / sqrt(R), sprintf('returns, chain %d, dwell %g', it, mdw));
        if mdw > 10
            verifyLessThan(tc, mean(H(:, 2)), h - 0.015);           % the plug-in's bias with few switches
        end
    end
end
end

function test_smoothed_labels_floor(tc)
% stationary labels whose runs are at least 6 windows (the smoothing's floor): the dwell reference
% from the floor, bias-corrected for the number of runs, gives about 1 for memoryless dwell above
% it at every mean run (from 1 window it would give 0.45-0.72; uncorrected, 0.96 and 0.94
% here); no nonstationarity with a floor
rng(12);
T = [0 .5 .5; .5 0 .5; .5 .5 0];
for mu = [4 14]
    D = nan(40, 3);
    for r = 1:40
        x = semi_markov(T, 990, 6, mu);
        M = sequence_measures({x}, 3, struct('n_surr', 10, 'min_run', 6));
        D(r, :) = M.dwell_cov_ratio;
        verifyTrue(tc, isnan(M.nonstationarity));
    end
    verifyLessThan(tc, abs(mean(D(:), 'omitnan') - 1), 4 * std(D(:), 'omitnan') / sqrt(nnz(~isnan(D))), ...
        sprintf('mean run above the floor %g', mu));
    M1 = sequence_measures({x}, 3, struct('n_surr', 10));        % no floor given: far below 1
    verifyLessThan(tc, mean(M1.dwell_cov_ratio, 'omitnan'), 0.8);
    verifyFalse(tc, isnan(M1.nonstationarity));
end
end

function x = semi_markov(T, n, floor_, mu)
% labels of a first-order switch chain T whose runs are floor_ + a geometric number of windows of mean mu
x = zeros(1, 0);  s = randi(size(T, 1));  q = 1 / (mu + 1);  cT = cumsum(T, 2);
while numel(x) < n
    d = floor_;
    while rand > q, d = d + 1; end
    x = [x, repmat(s, 1, d)]; %#ok<AGROW>
    s = find(rand < cT(s, :), 1);
end
x = x(1:n);
end
