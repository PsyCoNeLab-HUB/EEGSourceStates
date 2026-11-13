function tests = test_duration_checks
%TEST_DURATION_CHECKS Tests of the duration checks of stage 4 (duration_rank_summary).
%   From the pipeline folder:  results = runtests('tests');  table(results)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, '4- Analysis'), fullfile(root, '4- Analysis', 'fun'));
tc.TestData.opts = struct('n_perm', 2000, 'seed', 7, 'outlier_iqr', 3);
end

function test_planted_shift_is_found(tc)
% durations of A longer by 0.2 s: small rank p, shift near 0.2
rs = RandStream('mt19937ar', 'Seed', 1);
n = 40;
inA = [true(n, 1); false(n, 1)];
dur = 0.6 + 0.1 * randn(rs, 2 * n, 1) + 0.2 * inA;
cov = 30 + 5 * randn(rs, 2 * n, 1);                       % unrelated to duration
R = duration_rank_summary(dur, cov, inA, '', tc.TestData.opts);
verifyEqual(tc, R.rank_test, "Wilcoxon rank sum");
verifyEqual(tc, [R.N_A, R.N_B], [n, n]);
verifyLessThan(tc, R.rank_p, 0.001);
verifyEqual(tc, R.hl_shift, 0.2, 'AbsTol', 0.06);
verifyGreaterThan(tc, R.cliff_delta, 0.6);
verifyGreaterThan(tc, R.g, 1.2);
verifyLessThan(tc, R.r2_on_coverage, 0.15);
verifyLessThan(tc, R.p_beyond_coverage, 0.001);            % coverage does not explain it
verifyEqual(tc, R.diff_beyond_coverage, 0.2, 'AbsTol', 0.06);
end

function test_durations_that_follow_coverage(tc)
% A covers more of the state and its runs are longer for that reason only:
% large raw g, R^2 near 1, nothing left after coverage
rs = RandStream('mt19937ar', 'Seed', 4);
n = 40;
inA = [true(n, 1); false(n, 1)];
cov = 30 + 8 * randn(rs, 2 * n, 1) + 8 * inA;
dur = 0.3 + 0.01 * cov + 0.0002 * cov .^ 2 + 0.005 * randn(rs, 2 * n, 1);
R = duration_rank_summary(dur, cov, inA, [], tc.TestData.opts);
verifyGreaterThan(tc, R.g, 0.7);
verifyGreaterThan(tc, R.r2_on_coverage, 0.95);
verifyLessThan(tc, abs(R.d_beyond_coverage), 0.5);
verifyGreaterThan(tc, R.p_beyond_coverage, 0.05);
end

function test_outlier_is_flagged_and_changes_g(tc)
% no difference but one recording of A with a 10-fold duration
rs = RandStream('mt19937ar', 'Seed', 3);
n = 15;
inA = [true(n, 1); false(n, 1)];
dur = 0.05 * randn(rs, 2 * n, 1);
dur(2:n) = dur(2:n) - mean(dur(2:n)) + 0.6;               % equal means without the outlier
dur(n + 1:end) = dur(n + 1:end) - mean(dur(n + 1:end)) + 0.6;
dur(1) = 6;
[R, o] = duration_rank_summary(dur, 30 + randn(rs, 2 * n, 1), inA, '', tc.TestData.opts);
verifyEqual(tc, find(o), 1);
verifyEqual(tc, [R.n_outliers, R.n_outliers_A, R.n_outliers_B], [1, 1, 0]);
verifyGreaterThan(tc, R.g, 0.3);
verifyLessThan(tc, abs(R.g_without_outliers), 0.01);
verifyGreaterThan(tc, R.rank_p, 0.05);                     % ranks ignore the size of the outlier
end

function test_outliers_are_judged_within_their_stratum(tc)
% a duration far above its own stratum is an outlier there, though usual
% for the pooled recordings (the other stratum's durations are longer)
rs = RandStream('mt19937ar', 'Seed', 4);
n = 20;
st = [repmat("D1", 2 * n, 1); repmat("D2", 2 * n, 1)];
inA = repmat([true(n, 1); false(n, 1)], 2, 1);
dur = 0.5 + 0.05 * randn(rs, 4 * n, 1) + 2 * (st == "D2");
dur(1) = 1.2;
cov = 30 + randn(rs, 4 * n, 1);
[~, o] = duration_rank_summary(dur, cov, inA, st, tc.TestData.opts);
verifyEqual(tc, find(o), 1);
[~, o] = duration_rank_summary(dur, cov, inA, '', tc.TestData.opts);
verifyFalse(tc, any(o));
end

function test_van_elteren_ignores_a_stratum_effect(tc)
% stratum D2 has longer durations and holds most of A; no group effect within
% either stratum: van Elteren finds none, the pooled rank sum does
rs = RandStream('mt19937ar', 'Seed', 5);
st = [repmat("D1", 50, 1); repmat("D2", 50, 1)];
inA = [true(10, 1); false(40, 1); true(40, 1); false(10, 1)];
dur = 0.5 + 0.05 * randn(rs, 100, 1) + 0.3 * (st == "D2");
cov = 30 + 5 * randn(rs, 100, 1);
Rs = duration_rank_summary(dur, cov, inA, st, tc.TestData.opts);
Rp = duration_rank_summary(dur, cov, inA, '', tc.TestData.opts);
verifyEqual(tc, Rs.rank_test, "van Elteren");
verifyGreaterThan(tc, Rs.rank_p, 0.05);
verifyLessThan(tc, Rp.rank_p, 0.001);
verifyLessThan(tc, abs(Rs.hl_shift), 0.05);                % pairs within strata only
verifyGreaterThan(tc, Rp.hl_shift, 0.15);
verifyLessThan(tc, abs(Rs.d_beyond_coverage), 0.5);        % stratum indicators in the coverage model
end

function test_one_stratum_or_missing_values(tc)
% a single stratum is no stratification; NaN durations (state never
% visited) and recordings without a stratum are left out
rs = RandStream('mt19937ar', 'Seed', 6);
n = 20;
inA = [true(n, 1); false(n, 1)];
dur = 0.6 + 0.1 * randn(rs, 2 * n, 1);
cov = 30 + 5 * randn(rs, 2 * n, 1);
R1 = duration_rank_summary(dur, cov, inA, repmat("D1", 2 * n, 1), tc.TestData.opts);
R0 = duration_rank_summary(dur, cov, inA, '', tc.TestData.opts);
verifyEqual(tc, R1.rank_test, "Wilcoxon rank sum");
verifyEqual(tc, R1.rank_p, R0.rank_p);
dur([1 2 n + 1]) = NaN;
st = [repmat("D1", n, 1); repmat("D2", n, 1)];
st(3) = missing;
R = duration_rank_summary(dur, cov, inA, st, tc.TestData.opts);
verifyEqual(tc, [R.N_A, R.N_B], [n - 3, n - 1]);
R = duration_rank_summary(dur(1:n), cov(1:n), inA(1:n), '', tc.TestData.opts);   % one group only
verifyTrue(tc, isnan(R.rank_p) && isnan(R.g));
end

function test_seed_gives_reproducible_p(tc)
rs = RandStream('mt19937ar', 'Seed', 8);
n = 25;
inA = [true(n, 1); false(n, 1)];
dur = 0.6 + 0.1 * randn(rs, 2 * n, 1) + 0.05 * inA;
cov = 30 + 5 * randn(rs, 2 * n, 1);
st = repmat(["D1"; "D2"], n, 1);
a = duration_rank_summary(dur, cov, inA, st, tc.TestData.opts);
b = duration_rank_summary(dur, cov, inA, st, tc.TestData.opts);
verifyEqual(tc, a, b);
o = tc.TestData.opts;  o.seed = 99;
c = duration_rank_summary(dur, cov, inA, st, o);
verifyEqual(tc, c.rank_p, a.rank_p, 'AbsTol', 0.03);       % another seed: the same p up to Monte Carlo error
verifyEqual(tc, c.g, a.g);
end

function test_difference_beyond_coverage_is_not_shrunk(tc)
% A covers more of the state AND its runs are longer beyond that (d = 0.8 on
% the residual SD): the ANCOVA (group in the model) recovers it; the
% residuals of a fit without the group (compared below) take part of it
% away with the coverage
rs = RandStream('mt19937ar', 'Seed', 9);
n = 150;
inA = [true(n, 1); false(n, 1)];
cov = 30 + 8 * randn(rs, 2 * n, 1) + 12 * inA;
dur = 0.3 + 0.01 * cov + 0.04 * inA + 0.05 * randn(rs, 2 * n, 1);
o = tc.TestData.opts;  o.n_perm = 999;
R = duration_rank_summary(dur, cov, inA, '', o);
verifyEqual(tc, R.d_beyond_coverage, 0.8, 'AbsTol', 0.2);
verifyEqual(tc, R.diff_beyond_coverage, 0.04, 'AbsTol', 0.015);
verifyLessThan(tc, R.p_beyond_coverage, 0.002);                  % 1 / (999 + 1): no permutation as large
c = cov - mean(cov);  X = [ones(2 * n, 1), c, c .^ 2];            % residuals of a fit without the group
res = dur - X * (X \ dur);
g_old = (mean(res(inA)) - mean(res(~inA))) / std(res);
verifyLessThan(tc, g_old, R.d_beyond_coverage - 0.2);
end
