function blocks_null(n_sim, n_perm)
%BLOCKS_NULL Family-wise error of the group comparison with exchangeability blocks (S.exchangeability_blocks) under the null.
%   blocks_null()               the documented sizes
%   blocks_null(n_sim)          fewer datasets, for a quick check
%   blocks_null(n_sim, n_perm)  also fewer permutations
%
%   Reproduces the table "Exchangeability blocks" of docs/validation.md
%   (section "Sign flips and permutations under the null"), with the
%   current perm_ancova_maxT of this repository.
%   Data: two sites (blocks) of 20 recordings, no group difference within
%   either; K = 5 columns:
%   - balanced: 10 + 10 per site; the second site's values 2 x as
%     variable and raised by 1;
%   - confounded: 15 A + 5 B in the first site, 5 A + 15 B in the
%     second; the second site's values raised by 1 (same SD);
%   - confounded, unequal spread: the same, the second site also 2 x as
%     variable.
%   Each with: permutations over all recordings (no blocks, the 1.4.0
%   default), the site as covariate (no blocks), blocks
%   (S.exchangeability_blocks: permutations within the sites, a variance
%   group per group x site), blocks and the site as covariate.
%   Defaults (those of the documented table): n_sim = 2000 datasets per
%   case, n_perm = 999 permutations.
%   Seeds: rng(1) before the datasets of each case; perm_ancova_maxT's
%   seed is the dataset's number.
%   Prints per case and analysis: the share of datasets with p_unc <= 0.05
%   in column 1 and with any p_maxT <= 0.05, with 95% Wilson intervals.
%   Run time with the defaults: about 1.5 minutes (one core).
if nargin < 1 || isempty(n_sim), n_sim = 2000; end
if nargin < 2 || isempty(n_perm), n_perm = 999; end
validation_setup();
K = 5;
site = [ones(20, 1); 2 * ones(20, 1)];
cases = {'balanced, site 2 more variable and higher', 'confounded, site 2 higher', ...
    'confounded, site 2 higher and more variable'};
analyses = {'no blocks', 'site as covariate', 'blocks', 'blocks + site as covariate'};
fprintf('Exchangeability blocks under the null: 2 sites of 20, %d columns, %d datasets, %d permutations\n', ...
    K, n_sim, n_perm);
for c = 1:numel(cases)
    if c == 1
        isB = [false(10, 1); true(10, 1); false(10, 1); true(10, 1)];
    else
        isB = [false(15, 1); true(5, 1); false(5, 1); true(15, 1)];
    end
    sd2 = 1 + (c ~= 2);
    for a = 1:numel(analyses)
        rng(1);
        one = false(n_sim, 1);  fw = false(n_sim, 1);
        for s = 1:n_sim
            Y = randn(40, K) .* (1 + (sd2 - 1) * (site == 2)) + (site == 2);
            o = struct('n_perm', n_perm, 'seed', s, 'n_boot', 0);
            Z = [];
            if a == 2 || a == 4, Z = double(site == 2); end
            if a >= 3, o.blocks = site; end
            R = perm_ancova_maxT(Y, isB, Z, o);
            one(s) = R.p_unc(1) <= 0.05;
            fw(s) = any(R.p_maxT <= 0.05);
        end
        [l1, h1] = wilson(sum(one), n_sim);  [l2, h2] = wilson(sum(fw), n_sim);
        fprintf('%-46s %-27s one test %.3f (%.3f-%.3f)   family-wise error %.3f (%.3f-%.3f)\n', cases{c}, ...
            analyses{a}, mean(one), l1, h1, mean(fw), l2, h2);
    end
end
end

function [lo, hi] = wilson(k, n)
% Wilson score interval of a binomial proportion k / n (95%)
z = 1.96;  p = k / n;
c = (p + z ^ 2 / (2 * n)) / (1 + z ^ 2 / n);
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / (1 + z ^ 2 / n);
lo = max(0, c - h);  hi = min(1, c + h);
end
