function [R, outlier] = duration_rank_summary(duration, coverage, inA, strata, opts)
%DURATION_RANK_SUMMARY Rank-based, outlier and coverage checks of a group difference in state duration.
%   [R, outlier] = duration_rank_summary(duration, coverage, inA, strata, opts)
%   duration  each recording's mean duration of one state (NaN = none)
%   coverage  its coverage of the same state, from the same labels
%   inA       true for the recordings of the comparison's first group (A);
%             every effect is A - B, as in the stage 4 tables
%   strata    each recording's stratum (site, dataset; text or numbers), or
%             '' / [] / one level for none; recordings without a stratum are
%             left out when there are strata
%   opts      .n_perm (10000), .seed, .outlier_iqr (3), .null ('permutation'
%             or 'sign_flip': the null of p_beyond_coverage, perm_ancova_maxT)
%   R, one table row:
%     N_A, N_B, median_A, iqr_A, median_B, iqr_B
%     hl_shift      Hodges-Lehmann shift: median of the differences A - B
%                   over all pairs of recordings of the same stratum
%     cliff_delta   mean sign of the same differences
%     rank_test, rank_p   van Elteren's test with two or more strata (in each
%                   stratum, the rank sum of A minus its expectation, over
%                   n + 1, summed), else the Wilcoxon rank sum (the same with
%                   one stratum); groups permuted within strata, two-sided p
%     g, g_without_outliers   Hedges' g of the durations, with and without
%                   the outliers: recordings more than outlier_iqr IQR
%                   beyond the quartiles of their stratum (both groups
%                   together); n_outliers, n_outliers_A, n_outliers_B
%     r2_on_coverage  R^2 of duration on coverage (linear and quadratic,
%                   with stratum indicators): how much of the duration the
%                   coverage of the same labels already gives
%     diff_beyond_coverage, d_beyond_coverage, p_beyond_coverage   whether
%                   durations differ beyond coverage: the group term of the
%                   ANCOVA duration ~ group + coverage + coverage^2 (+ stratum
%                   indicators), as stage 4 tests (perm_ancova_maxT: Welch-type
%                   G, Freedman-Lane permutations or sign flips): the adjusted difference A - B
%                   (s), over the pooled residual SD, and its p. Residuals
%                   of duration on coverage fitted without the group would
%                   remove part of the group difference too when coverage
%                   differs between the groups (in a simulation a planted d
%                   of 0.80 came out as 0.60, power 0.54 against 0.63)
%   outlier   logical, one per recording (false for those left out)
if nargin < 5, opts = struct(); end
def = struct('n_perm', 10000, 'seed', 1, 'outlier_iqr', 3, 'null', 'permutation');
for f = fieldnames(def)', if ~isfield(opts, f{1}), opts.(f{1}) = def.(f{1}); end, end
duration = double(duration(:));  coverage = double(coverage(:));  inA = logical(inA(:));
n = numel(duration);
if nargin < 4 || isempty(strata) || (ischar(strata) && isempty(strata)), strata = strings(n, 1); end
strata = string(strata(:));
use_strata = numel(unique(strata(~ismissing(strata) & strata ~= ""))) >= 2;
if ~use_strata, strata(:) = "all"; end
ok = ~isnan(duration) & ~isnan(coverage) & ~ismissing(strata) & strata ~= "";
outlier = false(n, 1);
y = duration(ok);  c = coverage(ok);  a = inA(ok);  st = strata(ok);
[~, ~, sid] = unique(st);
names = {'N_A', 'N_B', 'median_A', 'iqr_A', 'median_B', 'iqr_B', 'hl_shift', 'cliff_delta', 'rank_test', ...
    'rank_statistic', 'rank_p', 'g', 'g_without_outliers', 'n_outliers', 'n_outliers_A', 'n_outliers_B', ...
    'r2_on_coverage', 'diff_beyond_coverage', 'd_beyond_coverage', 'p_beyond_coverage'};
test = "Wilcoxon rank sum";
if use_strata, test = "van Elteren"; end
R = cell2table({nnz(a), nnz(~a), NaN, NaN, NaN, NaN, NaN, NaN, test, NaN, NaN, NaN, NaN, 0, 0, 0, NaN, NaN, NaN, NaN}, ...
    'VariableNames', names);
if nnz(a) < 2 || nnz(~a) < 2, return; end
R.median_A = median(y(a));  R.iqr_A = iqr(y(a));
R.median_B = median(y(~a));  R.iqr_B = iqr(y(~a));
d = [];
for s = 1:max(sid)                                       % pairs within each stratum
    ya = y(a & sid == s);  yb = y(~a & sid == s);
    dd = ya - yb';
    d = [d; dd(:)]; %#ok<AGROW>
end
if ~isempty(d)
    R.hl_shift = median(d);
    R.cliff_delta = mean(sign(d));
end

% rank test, groups permuted within strata
rs = RandStream('mt19937ar', 'Seed', opts.seed);
ranks = cell(max(sid), 1);
for s = 1:max(sid), ranks{s} = tiedrank(y(sid == s)); end
stat = @(g) van_elteren(ranks, g, sid);
R.rank_statistic = stat(a);
null = zeros(opts.n_perm, 1);
for p = 1:opts.n_perm, null(p) = stat(permute_within(a, sid, rs)); end
R.rank_p = (1 + nnz(abs(null) >= abs(R.rank_statistic) - 1e-12)) / (1 + opts.n_perm);

% outliers within each stratum
o = false(size(y));
for s = 1:max(sid)
    i = sid == s;
    q = quantile(y(i), [0.25 0.75]);
    o(i) = y(i) > q(2) + opts.outlier_iqr * diff(q) | y(i) < q(1) - opts.outlier_iqr * diff(q);
end
outlier(ok) = o;
R.g = hedges_g(y(a), y(~a));
R.n_outliers = nnz(o);  R.n_outliers_A = nnz(o & a);  R.n_outliers_B = nnz(o & ~a);
if nnz(a & ~o) >= 2 && nnz(~a & ~o) >= 2, R.g_without_outliers = hedges_g(y(a & ~o), y(~a & ~o)); end

% duration beyond coverage: ANCOVA with the group in the model (coverage
% centred before squaring, the same model, better conditioned)
cc = c - mean(c);
Z = [cc, cc .^ 2];
if use_strata, Z = [Z, double(sid == 2:max(sid))]; end
X = [ones(numel(y), 1), Z];
res = y - X * (X \ y);
R.r2_on_coverage = 1 - sum(res .^ 2) / sum((y - mean(y)) .^ 2);
A = perm_ancova_maxT(y, a, Z, struct('n_perm', opts.n_perm, 'seed', opts.seed, 'n_boot', 0, 'null', opts.null));
R.diff_beyond_coverage = A.diff;
if isfinite(A.diff)                           % over the residual SD of the same model (no J)
    X1 = [ones(numel(y), 1), double(a), Z];
    R.d_beyond_coverage = A.diff / sqrt(sum((y - X1 * (X1 \ y)) .^ 2) / (numel(y) - size(X1, 2)));
else
    R.d_beyond_coverage = NaN;
end
R.p_beyond_coverage = A.p_unc;
end

function t = van_elteren(ranks, g, sid)
% sum over strata of (rank sum of group g - its expectation) / (n + 1)
t = 0;
for s = 1:numel(ranks)
    gi = g(sid == s);
    n = numel(gi);
    t = t + (sum(ranks{s}(gi)) - nnz(gi) * (n + 1) / 2) / (n + 1);
end
end

function g = permute_within(g, sid, rs)
for s = 1:max(sid)
    i = find(sid == s);
    g(i) = g(i(randperm(rs, numel(i))));
end
end
