function paired_null(n_sim, n_perm)
%PAIRED_NULL Error rates of the paired sign-flip test (perm_paired_maxT) under the null.
%   paired_null()               the documented sizes
%   paired_null(n_sim)          fewer datasets, for a quick check
%   paired_null(n_sim, n_perm)  also fewer sign flips
%
%   Reproduces the table "Paired comparisons under the null" of
%   docs/validation.md (section "Sign flips and permutations under the
%   null"), with the current perm_paired_maxT of this repository.
%   Data: n subjects recorded twice, K = 5 columns (the same subjects),
%   each subject with its own level per column (SD 1) and the two
%   recordings with noise around it, no change on average:
%   - normal: noise SD 0.5 in both recordings (exchangeable: exact);
%   - skewed values: each recording's noise a standardised chi-square with
%     4 df (skewness 1.41), the same law in both recordings (exchangeable:
%     their difference is symmetric, so exact);
%   - more variable second recording: noise SD 0.5 and 1.5 (normal: the
%     difference is still symmetric);
%   - skewed differences: the change itself a standardised chi-square with
%     4 df, mean 0 (not exchangeable: the sign flips assume a symmetric
%     difference; approximate);
%   - covariate: a covariate that changes between the recordings (normal),
%     every column's change following it (slope 0.3 per SD), the test
%     adjusted for its uncentred change (Freedman-Lane sign flips; PALM's
%     -ise; approximate).
%   n = 8, 12, 20, 40 subjects (n = 8: all 2^8 sign patterns; the
%   others: n_perm random patterns).
%   Defaults (those of the documented table): n_sim = 4000 datasets per
%   case, n_perm = 999 sign flips.
%   Seeds: rng(1) before the datasets of each case; perm_paired_maxT's
%   seed is the dataset's number.
%   Prints per case and n: the share of datasets with p_unc <= 0.05 in
%   column 1 (one test) and with any p_maxT <= 0.05 (family-wise error over
%   the 5 columns), each with its 95% Wilson interval.
%   Run time with the defaults: about 2.5 minutes (one core).
if nargin < 1 || isempty(n_sim), n_sim = 4000; end
if nargin < 2 || isempty(n_perm), n_perm = 999; end
validation_setup();
K = 5;
cases = {'normal', 'skewed values', 'more variable second recording', 'skewed differences', 'covariate'};
fprintf('Paired sign flips under the null: %d columns, %d datasets per case, %d sign flips (all patterns when 2^n - 1 <= %d)\n', ...
    K, n_sim, n_perm, n_perm);
for c = 1:numel(cases)
    for n = [8, 12, 20, 40]
        rng(1);
        one = false(n_sim, 1);  fw = false(n_sim, 1);
        for s = 1:n_sim
            lev = randn(n, K);
            Z = [];  ctr = [];
            switch cases{c}
                case 'normal'
                    Y0 = lev + 0.5 * randn(n, K);  Y1 = lev + 0.5 * randn(n, K);
                case 'skewed values'
                    Y0 = lev + 0.5 * chi4(n, K);  Y1 = lev + 0.5 * chi4(n, K);
                case 'more variable second recording'
                    Y0 = lev + 0.5 * randn(n, K);  Y1 = lev + 1.5 * randn(n, K);
                case 'skewed differences'
                    Y0 = lev;  Y1 = lev + 0.7 * chi4(n, K);
                case 'covariate'
                    v0 = randn(n, 1);  v1 = randn(n, 1);
                    Y0 = lev + 0.5 * randn(n, K) + 0.3 * v0;  Y1 = lev + 0.5 * randn(n, K) + 0.3 * v1;
                    Z = v1 - v0;  ctr = false;
            end
            R = perm_paired_maxT(Y1, Y0, Z, struct('n_perm', n_perm, 'seed', s, 'n_boot', 0, 'centre', ctr));
            one(s) = R.p_unc(1) <= 0.05;
            fw(s) = any(R.p_maxT <= 0.05);
        end
        [l1, h1] = wilson(sum(one), n_sim);  [l2, h2] = wilson(sum(fw), n_sim);
        fprintf('%-32s n = %2d   one test %.3f (%.3f-%.3f)   family-wise error %.3f (%.3f-%.3f)\n', cases{c}, n, ...
            mean(one), l1, h1, mean(fw), l2, h2);
    end
end
end

function x = chi4(n, K)
% standardised chi-square with 4 degrees of freedom: mean 0, SD 1, skewness sqrt(2)
x = (chi2rnd(4, n, K) - 4) / sqrt(8);
end

function [lo, hi] = wilson(k, n)
% Wilson score interval of a binomial proportion k / n (95%)
z = 1.96;  p = k / n;
c = (p + z ^ 2 / (2 * n)) / (1 + z ^ 2 / n);
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / (1 + z ^ 2 / n);
lo = max(0, c - h);  hi = min(1, c + h);
end
