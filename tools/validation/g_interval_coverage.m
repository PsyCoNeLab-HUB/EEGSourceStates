function T = g_interval_coverage(n_sim, n_boot)
%G_INTERVAL_COVERAGE Coverage of three 95% intervals of Hedges' g (docs/validation.md, "Effect size with covariates").
%   T = g_interval_coverage()                the documented sizes
%   T = g_interval_coverage(n_sim, n_boot)   fewer datasets or resamples
%
%   For Hedges' g of two groups without covariates (hedges_g): how often
%   the 95% interval covers the true standardised difference, for
%   - the percentile bootstrap (the pipeline's interval before 1.4.0),
%   - the BCa bootstrap (bca_interval, the pipeline's interval since 1.4.0),
%   - the noncentral t interval (nct_g_interval; exact for normal values
%     with equal variances),
%   the bootstrap ones on the same resamples, drawn as perm_ancova_maxT
%   draws them (subjects resampled within each group).
%   Cases: 20 + 20 (delta 0.5), 10 + 30 (0.8), 30 + 30 (0), normal values
%   with equal SDs; 10 + 30 (0.5) with the group of 10 twice as variable;
%   20 + 20 (0.5) with skewed values (chi-square with 4 degrees of freedom,
%   standardised). The target is the difference of the means over the
%   pooled SD the groups' sizes give: sqrt(((nA - 1) sdA^2 + (nB - 1) sdB^2)
%   / (nA + nB - 2)).
%   Defaults: n_sim = 2000 datasets per case, n_boot = 2000 resamples (the
%   pipeline's). Seeds: dataset i of case c from RandStream('mrg32k3a',
%   'Seed', 9000 c + i). Uses an open parallel pool (parfor over the
%   datasets); without one it runs serially.
%   T: one row per case: the coverage of each interval (and its Monte Carlo
%   SE, about 0.005), and its mean width.
if nargin < 1 || isempty(n_sim), n_sim = 2000; end
if nargin < 2 || isempty(n_boot), n_boot = 2000; end
[~, n_workers] = validation_setup();
%        nA  nB  delta sdA sdB skewed
cases = [20  20  0.5   1   1   0
         10  30  0.8   1   1   0
         30  30  0     1   1   0
         10  30  0.5   2   1   0
         20  20  0.5   1   1   1];
T = table();
for c = 1:size(cases, 1)
    nA = cases(c, 1);  nB = cases(c, 2);  delta = cases(c, 3);  sdA = cases(c, 4);  sdB = cases(c, 5);
    skewed = cases(c, 6) == 1;
    target = delta / sqrt(((nA - 1) * sdA ^ 2 + (nB - 1) * sdB ^ 2) / (nA + nB - 2));
    cov = false(n_sim, 3);  wid = nan(n_sim, 3);
    parfor (i = 1:n_sim, n_workers)
        rs = RandStream('mrg32k3a', 'Seed', 9000 * c + i);
        a = sdA * draw(rs, nA, skewed);
        b = delta + sdB * draw(rs, nB, skewed);
        g = hedges_g(b, a);
        rb = RandStream('mrg32k3a', 'Seed', i);
        gb = zeros(n_boot, 1);
        for k = 1:n_boot
            gb(k) = hedges_g(b(randi(rb, nB, nB, 1)), a(randi(rb, nA, nA, 1)));
        end
        gj = [arrayfun(@(j) hedges_g(b, a([1:j - 1, j + 1:nA])), (1:nA)'); ...
              arrayfun(@(j) hedges_g(b([1:j - 1, j + 1:nB]), a), (1:nB)')];
        q = prctile(gb, [2.5, 97.5]);
        [blo, bhi] = bca_interval(g, gb, gj, 0.05, [ones(nA, 1); 2 * ones(nB, 1)]);
        [nlo, nhi] = nct_g_interval(g, nA, nB);
        lo = [q(1), blo, nlo];  hi = [q(2), bhi, nhi];
        cov(i, :) = lo <= target & target <= hi;
        wid(i, :) = hi - lo;
    end
    p = mean(cov, 1);
    T = [T; table(nA, nB, delta, sdA, sdB, skewed, target, p(1), p(2), p(3), ...
        sqrt(0.95 * 0.05 / n_sim), mean(wid(:, 1)), mean(wid(:, 2)), mean(wid(:, 3)), ...
        'VariableNames', {'nA', 'nB', 'delta', 'sdA', 'sdB', 'skewed', 'target', 'percentile', 'bca', 'nct', ...
        'mc_se', 'width_percentile', 'width_bca', 'width_nct'})]; %#ok<AGROW>
    fprintf('%d + %d, delta %.1f, SD %g/%g%s: percentile %.3f, BCa %.3f, noncentral t %.3f\n', nA, nB, delta, ...
        sdA, sdB, repmat(', skewed', 1, skewed), p(1), p(2), p(3));
end
end

function x = draw(rs, n, skewed)
% n values of mean 0 and SD 1: normal, or chi-square (4 df) standardised
if skewed
    x = (sum(randn(rs, n, 4) .^ 2, 2) - 4) / sqrt(8);
else
    x = randn(rs, n, 1);
end
end
