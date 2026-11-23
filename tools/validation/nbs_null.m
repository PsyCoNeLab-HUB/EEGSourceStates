function T = nbs_null(n_sim, n_perm)
%NBS_NULL Family-wise error of the network-based statistic under the null (docs/validation.md, "Sign flips and permutations under the null").
%   T = nbs_null()                 the documented sizes
%   T = nbs_null(n_sim)            fewer datasets, for a quick check
%   T = nbs_null(n_sim, n_perm)    also fewer permutations or sign flips
%
%   The pipeline's NBS (compute_NBS_analysis, as static_analysis calls it:
%   the Welch-type G of every edge as z on its own degrees of freedom,
%   its null from permutations (S.group_test 'permutation', the default) or
%   sign flips ('sign_flip') of the residuals of the model without the
%   group (Freedman-Lane), NBS 1.2's NBSstats with
%   the primary threshold 3.1 and the component extent, p = (b + 1) /
%   (K + 1), p_both = min(1, 2 p)) on datasets without any group
%   difference: how often a comparison has a component with p_both <=
%   0.05 (the error of the comparison over both contrasts; nominal 0.05),
%   and how often each contrast has one with p <= 0.05 (its own alpha).
%   Data: 68 regions (2,278 edges), edges 0.2 + s (a g + b (u_i + u_j) /
%   sqrt(2) + c e_ij): a recording-wide factor g, a factor u of each
%   region and the edge's own noise e, all standard normal, a^2 = 0.2,
%   b^2 = 0.3, c^2 = 0.5 (edges of one recording correlated 0.2, 0.35 when
%   they share a region), s = 0.05. Cases:
%   - 20 + 20, the same s in both groups, no covariate;
%   - 20 + 20, with age as covariate: uniform over 20-50 years, 5 years
%     more in group B, adding 0.003 per year to every edge (about half of
%     s over the age range), in the data and in the model;
%   - 20 + 20, group A three times as variable (s = 0.15), no covariate;
%   - 10 + 30, the group of 10 three times as variable, no covariate;
%   - 10 + 30, three times as variable, with age as covariate;
%   - with skewed noise (g, u and e standardised chi-square with 4 degrees
%     of freedom, skewness 1.41, about that of real wPLI edges across
%     recordings): 20 + 20, with the same s and with group A three times as
%     variable; 10 + 30 with the same s, and with the group of 10 1.5 and 3
%     times as variable.
%   Each case with both nulls, on the same datasets.
%   Defaults: n_sim = 400 datasets per case (Monte Carlo SE of a rate of
%   0.05: 0.011), n_perm = 999 permutations or sign flips. Seeds: dataset i of case c
%   from RandStream('mrg32k3a', 'Seed', 11000 c + i); the permutations
%   from S.seed = i. compute_NBS_analysis writes its tables in a temporary
%   folder, deleted at the end; no network table (no enrichment, which
%   does not change the NBS), no figures.
%   T: one row per case and null: the rate of datasets with a component of p_both
%   <= 0.05, with one of p <= 0.05 in each contrast, and the mean number of
%   components above the threshold. Uses an open parallel pool (parfor over
%   the datasets); without one it runs serially.
if nargin < 1 || isempty(n_sim), n_sim = 400; end
if nargin < 2 || isempty(n_perm), n_perm = 999; end
[root, n_workers] = validation_setup();
addpath(fullfile(stage_folder(root, 'Analysis')), fullfile(stage_folder(root, 'Analysis'), 'fun', 'NBS'));
n = 68;
labels = cellstr(compose("R%02d", (1:n)'));
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
%        nA  nB  sd_ratio covariate skewed
cases = [20  20  1        0         0
         20  20  1        1         0
         20  20  3        0         0
         10  30  3        0         0
         10  30  3        1         0
         20  20  1        0         1
         20  20  3        0         1
         10  30  1        0         1
         10  30  1.5      0         1
         10  30  3        0         1];
T = table();
nulls = {'sign_flip', 'permutation'};
for cn = 1:2 * size(cases, 1)                     % each case with both nulls, on the same datasets
    c = ceil(cn / 2);  null = nulls{2 - mod(cn, 2)};
    nA = cases(c, 1);  nB = cases(c, 2);  ratio = cases(c, 3);  with_age = cases(c, 4) == 1;  skewed = cases(c, 5) == 1;
    hit = false(n_sim, 3);  n_comp = zeros(n_sim, 1);
    parfor (i = 1:n_sim, n_workers)
        rs = RandStream('mrg32k3a', 'Seed', 11000 * c + i);
        nr = nA + nB;
        isA = [true(nA, 1); false(nB, 1)];
        age = 20 + 30 * rand(rs, nr, 1) + 5 * ~isA;
        s = 0.05 * (1 + (ratio - 1) * isA);
        W = zeros(n, n, nr);
        for r = 1:nr
            u = noise(rs, n, 1, skewed);
            E = sqrt(0.2) * noise(rs, 1, 1, skewed) + sqrt(0.3) * (u + u') / sqrt(2) + sqrt(0.5) * noise(rs, n, n, skewed);
            A = triu(0.2 + s(r) * E + 0.003 * age(r) * with_age, 1);
            W(:, :, r) = A + A';
        end
        D = struct('roi_labels', {labels}, 'ids', {compose("S%02d", (1:nr)')}, ...
            'conn', reshape(W, [1, n, n, nr]), 'measures', {{'wpli'}});
        Ts = table(D.ids, [repmat("A", nA, 1); repmat("B", nB, 1)], age, 'VariableNames', {'ID', 'group', 'age'});
        S = struct('covariates', {{}}, 'categorical_covariates', {{}}, 'seed', i, 'figures', false, 'alpha', 0.05, ...
            'group_test', null, ...
            'nbs', struct('thresh', 3.1, 'perms', n_perm, 'size', 'extent'), 'enrichment', struct('n_perm', 0), ...
            'comparisons', struct('name', 'A - B', 'A', {{'group', '==', 'A'}}, 'B', {{'group', '==', 'B'}}));
        if with_age, S.covariates = {'age'}; end
        out = fullfile(tmp, sprintf('c%d_%d', c, i));
        R = compute_NBS_analysis(S, D, 1, Ts, table(), struct(), out, 'full');
        rmdir(out, 's');
        if height(R)
            hit(i, :) = [any(R.p_both <= 0.05), any(R.p(R.contrast == "A > B") <= 0.05), ...
                any(R.p(R.contrast == "B > A") <= 0.05)];
        end
        n_comp(i) = height(R);
    end
    p = mean(hit, 1);
    T = [T; table(nA, nB, ratio, with_age, skewed, string(null), p(1), p(2), p(3), mean(n_comp), ...
        sqrt(0.05 * 0.95 / n_sim), 'VariableNames', {'nA', 'nB', 'sd_ratio', 'covariate', 'skewed', 'null', ...
        'p_both', 'A_gt_B', 'B_gt_A', 'components', 'mc_se'})]; %#ok<AGROW>
    fprintf('%d + %d, SD ratio %g%s%s, %s: p_both <= 0.05 in %.3f; A > B %.3f, B > A %.3f (p <= 0.05); %.1f components\n', ...
        nA, nB, ratio, repmat(', age as covariate', 1, with_age), repmat(', skewed', 1, skewed), null, ...
        p(1), p(2), p(3), mean(n_comp));
end
end

function x = noise(rs, a, b, skewed)
% standard normal, or standardised chi-square with 4 degrees of freedom (skewness 1.41)
if skewed
    x = (sum(randn(rs, a, b, 4) .^ 2, 3) - 4) / sqrt(8);
else
    x = randn(rs, a, b);
end
end
