function tests = test_reference_statistics
%TEST_REFERENCE_STATISTICS The statistics of the states and the statistics stage against verified implementations.
%   From the pipeline folder:  results = runtests('tests/test_reference_statistics.m')
%   - perm_ancova_maxT without covariates: the Welch t equals MATLAB's
%     ttest2 (Vartype unequal); p_unc and the single-step max-T p of its
%     null (p_maxT is that null's step-down, stepdown_maxT, checked
%     against the closed testing of every subset) agree with PERMUTOOLS'
%     permuttest2 (Crosse et al. 2024; Welch t, max correction) within
%     Monte Carlo error;
%   - perm_ancova_maxT against PALM (Winkler et al. 2014): without and
%     with a covariate, the Welch t / Welch-type G and their degrees of
%     freedom equal PALM's v statistic and -savedof output, and p_unc and
%     p_maxT (z with each permutation's own df, -twotail) agree with PALM's
%     within Monte Carlo error; also for a column with missing values;
%     the same with sign flips (opts.null 'sign_flip', S.group_test)
%     against PALM's -ise; t_to_z equals PALM's palm_gtoz;
%   - perm_ancova_maxT with covariates: the adjusted group difference
%     equals fitlm's coefficient, and the adjusted g is that coefficient
%     over the pooled SD of the raw values times Hedges' J on nA + nB - 2
%     (hedges_g's g times the ratio of the differences); g_unadjusted is
%     hedges_g of the raw values;
%   - perm_partial_corr_maxT: the observed (partial) r, Pearson and
%     Spearman, equals MATLAB's corr / partialcorr and, without
%     covariates, PERMUTOOLS' permucorr; t_hc3 equals statsmodels'
%     OLS(...).fit(cov_type='HC3') t (values computed with statsmodels
%     0.14.5, and statsmodels itself when python3 has it); p_unc, p_maxT
%     and the permutation statistics equal those of the permutations redone
%     one at a time with the textbook HC3 sandwich of the full model;
%     with the wild bootstrap (S.correlation_test 'wild_bootstrap'), the
%     draws redone one at a time, and p against wildboottest's
%     WildboottestHC (Rademacher, null imposed, type 11) within Monte Carlo
%     error;
%   - hedges_g equals PERMUTOOLS' booteffectsize (Cohen's d, pooled SD,
%     bias-corrected), and perm_ancova_maxT's g uses it;
%   - bca_interval equals MATLAB's bootci 'bca' on the same resamples; with
%     groups as strata, its acceleration is the exact one for a difference
%     of means, and perm_ancova_maxT's interval of g is it; nct_g_interval
%     (tools/validation: the reference interval of the coverage check)
%     equals scipy's noncentral t (values computed with scipy 1.15.3);
%   - the duration checks (duration_rank_summary) with one stratum: the
%     rank test's p agrees with MATLAB's ranksum (exact) within Monte Carlo
%     error, Cliff's delta equals PERMUTOOLS' booteffectsize 'cliff';
%   - exchangeability blocks (perm_ancova_maxT, opts.blocks): G with the
%     compared groups crossed with the blocks as variance groups, its df,
%     p_unc and p_maxT against PALM with -eb (permutations within blocks)
%     and that -vg file, without and with a covariate, and with sign flips
%     (-ise); welch_G with two variance groups as labels equals its
%     logical form;
%   - paired comparisons (perm_paired_maxT): the t equals MATLAB's ttest
%     (paired) and FieldTrip's ft_statfun_depsamplesT; p_unc and p_maxT
%     agree with PERMUTOOLS' permuttest (paired, max correction) within
%     Monte Carlo error, and with PALM's one-sample test with -ise, without
%     and with covariates (Freedman-Lane); with 2^n - 1 <= n_perm the p
%     values equal a brute-force enumeration of the 2^n sign patterns and
%     PALM's exhaustive ones; g equals PERMUTOOLS' booteffectsize (paired,
%     cohen, correct: g_av) and its CI is bca_interval of the pairs;
%   - the adjusted Rand index of k_stability (the choice of the number of
%     states) equals rand_index(..., 'adjusted') (C. McComb's function, in
%     ClusteringPD; Hubert & Arabie 1985);
%   - p_maxT (every function above) is the step-down max-T p of the test's
%     null (stepdown_maxT): where a reference gives a max correction (PALM's
%     fwep, PERMUTOOLS' 'correct'), the single-step max-T p of the same
%     null is compared with it, and p_maxT is checked to be that null's
%     step-down, never above the single-step p and equal to it at the
%     strongest test; stepdown_maxT equals the closed testing of the max-T
%     tests of every subset (Marcus et al. 1976), enumerated.
%   PERMUTOOLS, PALM (github.com/andersonwinkler/PALM, commit 7c00e18)
%   and ClusteringPD are looked for in <toolboxes>/GitHub resources (or on
%   the path), statsmodels and wildboottest in
%   <toolboxes>/python-references (a Python virtual environment; else
%   python3); a test whose reference is missing is skipped (Incomplete),
%   not failed.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
S = static_test_settings();                   % with or without the states
S.parallel = false;
tc.TestData.S = setup_toolboxes(S);
tc.TestData.root = root;
end

function test_welch_t_equals_ttest2(tc)
rs = RandStream('mrg32k3a', 'Seed', 21);
n = 45;  isB = [false(20, 1); true(25, 1)];
Y = randn(rs, n, 6) .* [ones(20, 6); 2 * ones(25, 6)];      % unequal variances
Y(isB, 2) = Y(isB, 2) + 1;
R = perm_ancova_maxT(Y, isB, [], struct('n_perm', 199, 'seed', 1, 'n_boot', 0));
[~, ~, ~, st] = ttest2(Y(isB, :), Y(~isB, :), 'Vartype', 'unequal');
verifyEqual(tc, R.t, st.tstat', 'RelTol', 1e-10);
verifyEqual(tc, R.diff, (mean(Y(isB, :)) - mean(Y(~isB, :)))', 'AbsTol', 1e-12);
end

function test_permutation_p_against_permuttest2(tc)
pt = reference_folder(tc, 'permuttest2.m', 'PERMUTOOLS-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pt, 'IncludingSubfolders', true));
rs = RandStream('mrg32k3a', 'Seed', 22);
isB = [false(18, 1); true(24, 1)];
Y = randn(rs, 42, 8);
Y(isB, 1:2) = Y(isB, 1:2) + [0.9 0.5];
N = 20000;
[R, D] = perm_ancova_maxT(Y, isB, [], struct('n_perm', N, 'seed', 3, 'n_boot', 0));
[t1, p1] = permuttest2(Y(isB, :), Y(~isB, :), 'vartype', 'unequal', 'nperm', N, 'correct', 0, 'seed', 4);
[~, pm] = permuttest2(Y(isB, :), Y(~isB, :), 'vartype', 'unequal', 'nperm', N, 'correct', 1, 'seed', 4);
verifyEqual(tc, R.t, t1', 'RelTol', 1e-10);
% two Monte Carlo estimates of the same p: SD of their difference <= 0.005 at N = 20000
% (permuttest2 takes the maximum over the raw Welch t, perm_ancova_maxT over
% their z, as PALM: the same here, every column having the same subjects)
verifyEqual(tc, R.p_unc, p1', 'AbsTol', 0.02);
verifyEqual(tc, single_step(D), pm', 'AbsTol', 0.02);   % the null's max-T; p_maxT: its step-down
verify_stepdown(tc, R, D);
end

function test_welch_G_against_palm(tc)
% G and its Aspin-Welch df equal PALM's v statistic and -savedof output (to
% the 4 decimals of PALM's CSV files); p_unc and p_maxT agree with PALM's
% uncp and fwep (-twotail: |z| with each permutation's own df, the maximum
% over the columns) within Monte Carlo error; without covariates (Welch t,
% Welch-Satterthwaite df) and with one (Freedman-Lane, PALM's default)
pf = reference_folder(tc, 'palm.m', 'PALM-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pf));
rs = RandStream('mrg32k3a', 'Seed', 24);
nA = 12;  nB = 18;  n = nA + nB;
isB = [false(nA, 1); true(nB, 1)];
age = 20 + 40 * rand(rs, n, 1);
Y = randn(rs, n, 5) .* (1 + 1.5 * isB) + 0.03 * age;      % group B 2.5 x the SD
Y(:, 1) = Y(:, 1) + 1.2 * isB;
Y(:, 2) = 4 * Y(:, 2);                                     % a column on another scale
N = 10000;
for cov = [false, true]
    X = [ones(n, 1), double(isB)];  Z = [];
    if cov, X = [X, age]; Z = age; end %#ok<AGROW>
    [R, D] = perm_ancova_maxT(Y, isB, Z, struct('n_perm', N, 'seed', 5, 'n_boot', 0));
    P = run_palm(tc, Y, X, isB, N);
    verifyEqual(tc, R.t, P.G, 'AbsTol', 1e-4);
    verifyEqual(tc, R.df, P.df, 'AbsTol', 1e-4);
    verifyEqual(tc, R.p_unc, P.p_unc, 'AbsTol', mc_tol(P.p_unc, N));
    verifyEqual(tc, single_step(D), P.p_fwe, 'AbsTol', mc_tol(P.p_fwe, N));
    verify_stepdown(tc, R, D);
end
% a column with missing values: its permutations restricted to its subjects
% (cycle walking) against PALM on those subjects
Y([1:4, nA + (1:6)], 3) = NaN;
R = perm_ancova_maxT(Y, isB, age, struct('n_perm', N, 'seed', 5, 'n_boot', 0));
ok = ~isnan(Y(:, 3));
P = run_palm(tc, Y(ok, 3), [ones(nnz(ok), 1), double(isB(ok)), age(ok)], isB(ok), N);
verifyEqual(tc, R.t(3), P.G, 'AbsTol', 1e-4);
verifyEqual(tc, R.df(3), P.df, 'AbsTol', 1e-4);
verifyEqual(tc, R.p_unc(3), P.p_unc, 'AbsTol', mc_tol(P.p_unc, N));
end

function test_sign_flips_against_palm(tc)
% S.group_test 'sign_flip' (opts.null): G and df as above, p_unc and
% p_maxT against PALM with -ise (independent and symmetric errors: the
% residuals of the model without the group times random signs, then the
% full model refitted; Freedman-Lane, PALM's default) within Monte Carlo
% error; without and with a covariate, groups of unequal size and spread,
% and a column with missing values (its subjects' signs of the same draws)
pf = reference_folder(tc, 'palm.m', 'PALM-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pf));
rs = RandStream('mrg32k3a', 'Seed', 24);
nA = 12;  nB = 18;  n = nA + nB;
isB = [false(nA, 1); true(nB, 1)];
age = 20 + 40 * rand(rs, n, 1);
Y = randn(rs, n, 5) .* (1 + 1.5 * isB) + 0.03 * age;      % group B 2.5 x the SD
Y(:, 1) = Y(:, 1) + 1.2 * isB;
Y(:, 2) = 4 * Y(:, 2);
N = 10000;
o = struct('n_perm', N, 'seed', 5, 'n_boot', 0, 'null', 'sign_flip');
for cov = [false, true]
    X = [ones(n, 1), double(isB)];  Z = [];
    if cov, X = [X, age]; Z = age; end %#ok<AGROW>
    [R, D] = perm_ancova_maxT(Y, isB, Z, o);
    P = run_palm(tc, Y, X, isB, N, '-ise');
    verifyEqual(tc, R.t, P.G, 'AbsTol', 1e-4);
    verifyEqual(tc, R.df, P.df, 'AbsTol', 1e-4);
    verifyEqual(tc, R.p_unc, P.p_unc, 'AbsTol', mc_tol(P.p_unc, N));
    verifyEqual(tc, single_step(D), P.p_fwe, 'AbsTol', mc_tol(P.p_fwe, N));
    verify_stepdown(tc, R, D);
end
Rp = perm_ancova_maxT(Y, isB, age, rmfield(o, 'null'));  % the permutations: other draws, other p
verifyEqual(tc, Rp.t, R.t);
verifyNotEqual(tc, Rp.p_unc, R.p_unc);
Y([1:4, nA + (1:6)], 3) = NaN;
R = perm_ancova_maxT(Y, isB, age, o);
ok = ~isnan(Y(:, 3));
P = run_palm(tc, Y(ok, 3), [ones(nnz(ok), 1), double(isB(ok)), age(ok)], isB(ok), N, '-ise');
verifyEqual(tc, R.t(3), P.G, 'AbsTol', 1e-4);
verifyEqual(tc, R.p_unc(3), P.p_unc, 'AbsTol', mc_tol(P.p_unc, N));
end

function test_blocks_against_palm(tc)
% opts.blocks: permutations within blocks, variance groups = group x block;
% G, df, p_unc and p_maxT against PALM -eb (within) with the same -vg file,
% without and with a covariate; sign flips (-ise) with blocks as well
pf = reference_folder(tc, 'palm.m', 'PALM-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pf));
rs = RandStream('mrg32k3a', 'Seed', 31);
n = 40;
site = [ones(16, 1); 2 * ones(24, 1)];
isB = false(n, 1);  isB([1:6, 17:34]) = true;          % groups unevenly spread over the sites
age = 20 + 40 * rand(rs, n, 1);
Y = randn(rs, n, 5) .* (1 + 2 * (site == 2)) + 0.5 * (site == 2) + 0.03 * age;   % site 2: 3 x the SD
Y(:, 1) = Y(:, 1) + 1.2 * isB;
N = 10000;
vg = 2 * site - 1 + double(isB);
for flip = [false, true]
    o = struct('n_perm', N, 'seed', 5, 'n_boot', 0, 'blocks', site);
    extra = {};
    if flip, o.null = 'sign_flip'; extra = {'-ise'}; end
    for cov = [false, true]
        X = [ones(n, 1), double(isB)];  Z = [];
        if cov, X = [X, age]; Z = age; end %#ok<AGROW>
        [R, D] = perm_ancova_maxT(Y, isB, Z, o);
        P = run_palm_files(tc, Y, X, [0, 1, zeros(1, size(X, 2) - 2)], N, vg, site, extra{:});
        verifyEqual(tc, R.t, P.G, 'AbsTol', 1e-4, sprintf('flip %d, covariate %d', flip, cov));
        verifyEqual(tc, R.df, P.df, 'AbsTol', 1e-4);
        verifyEqual(tc, R.p_unc, P.p_unc, 'AbsTol', mc_tol(P.p_unc, N));
        verifyEqual(tc, single_step(D), P.p_fwe, 'AbsTol', mc_tol(P.p_fwe, N));
        verify_stepdown(tc, R, D);
    end
end
% without blocks the results are those of 1.4.0 (the same draws)
R0 = perm_ancova_maxT(Y, isB, age, struct('n_perm', 199, 'seed', 5, 'n_boot', 0));
R1 = perm_ancova_maxT(Y, isB, age, struct('n_perm', 199, 'seed', 5, 'n_boot', 0, 'blocks', []));
verifyEqual(tc, R1, R0);
end

function test_welch_G_labels_equal_logical(tc)
rs = RandStream('mrg32k3a', 'Seed', 32);
X = [ones(30, 1), [zeros(12, 1); ones(18, 1)], randn(rs, 30, 1)];
grp = X(:, 2) == 1;
Y = randn(rs, 30, 50) .* (1 + grp);
[G1, c1, d1] = welch_G(Y, X, [0; 1; 0], grp);
[G2, c2, d2] = welch_G(Y, X, [0; 1; 0], 1 + double(grp));
verifyEqual(tc, G2, G1, 'RelTol', 1e-10);
verifyEqual(tc, c2, c1, 'RelTol', 1e-10);
verifyEqual(tc, d2, d1, 'RelTol', 1e-10);
end

function test_paired_against_permutools(tc)
% perm_paired_maxT: t = ttest (paired), = permuttest's; p_unc and p_maxT
% within Monte Carlo error of permuttest (sign flips, max correction); g =
% booteffectsize paired cohen correct (g_av)
pt = reference_folder(tc, 'permuttest.m', 'PERMUTOOLS-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pt, 'IncludingSubfolders', true));
rs = RandStream('mrg32k3a', 'Seed', 33);
n = 20;  K = 6;
Y0 = randn(rs, n, K);  Y1 = Y0 + 0.5 * randn(rs, n, K);
Y1(:, 1) = Y1(:, 1) + 0.8;  Y1(:, 2) = 3 * Y1(:, 2);
N = 10000;
[R, D] = perm_paired_maxT(Y1, Y0, [], struct('n_perm', N, 'seed', 5, 'n_boot', 0));
[~, ~, ~, st] = ttest(Y1, Y0);
verifyEqual(tc, R.t, st.tstat', 'RelTol', 1e-12);
verifyEqual(tc, R.df, st.df', 'RelTol', 1e-12);
[~, t1, p1] = evalc('permuttest(Y1, Y0, ''nperm'', N, ''correct'', 0)');
[~, ~, pm] = evalc('permuttest(Y1, Y0, ''nperm'', N, ''correct'', 1)');
verifyEqual(tc, R.t, t1', 'RelTol', 1e-12);
verifyEqual(tc, R.p_unc, p1', 'AbsTol', mc_tol(p1', N));
verifyEqual(tc, single_step(D), pm', 'AbsTol', mc_tol(pm', N));
verify_stepdown(tc, R, D);
g = booteffectsize(Y1, Y0, 'paired', 1, 'effect', 'cohen', 'correct', 1);
verifyEqual(tc, R.g, g', 'RelTol', 1e-12);
verifyEqual(tc, R.g_unadjusted, g', 'RelTol', 1e-12);
verifyEqual(tc, R.d_z, (mean(Y1 - Y0) ./ std(Y1 - Y0))', 'RelTol', 1e-12);
verifyEqual(tc, [R.meanB, R.meanA, R.nA, R.nB], [mean(Y1)', mean(Y0)', repmat(n, K, 2)]);
end

function test_paired_exhaustive_brute_force(tc)
% 2^n - 1 <= n_perm: every sign pattern but the data's, p exact: equal to
% the share of all 2^n patterns (brute force), the data's included
rs = RandStream('mrg32k3a', 'Seed', 34);
n = 10;
y1 = randn(rs, n, 3);  y0 = randn(rs, n, 3);  y1(:, 1) = y1(:, 1) + 1;
[R, D] = perm_paired_maxT(y1, y0, [], struct('n_perm', 5000, 'seed', 1, 'n_boot', 0));
verifySize(tc, D.T, [2 ^ n - 1, 3]);
d = y1 - y0;
S = 1 - 2 * (dec2bin(0:2 ^ n - 1) == '1')';
t = zeros(2 ^ n, 3);
for j = 1:3
    x = d(:, j) .* S;
    t(:, j) = mean(x) ./ (std(x) / sqrt(n));
end
thr = abs(t(1, :)) * (1 - 1e-10);
verifyEqual(tc, R.p_unc, mean(abs(t) >= thr)', 'AbsTol', 1e-12);
pc = zeros(1, 3);                                  % step-down = closed testing of the max-T tests
for I = {1, 2, 3, [1 2], [1 3], [2 3], [1 2 3]}    % of every subset, on all 2^n patterns
    pI = mean(max(abs(t(:, I{1})), [], 2) >= max(abs(t(1, I{1}))) * (1 - 1e-10));
    pc(I{1}) = max(pc(I{1}), pI);
end
verifyEqual(tc, R.p_maxT, pc', 'AbsTol', 1e-12);
% a missing value: that column's pairs, the same patterns restricted to them
y1(3, 2) = NaN;
R = perm_paired_maxT(y1, y0, [], struct('n_perm', 5000, 'seed', 1, 'n_boot', 0));
x = d([1:2, 4:n], 2) .* S([1:2, 4:n], :);
t2 = mean(x) ./ (std(x) / sqrt(n - 1));
verifyEqual(tc, R.p_unc(2), mean(abs(t2) >= abs(t2(1)) * (1 - 1e-10)), 'AbsTol', 1e-12);
verifyEqual(tc, R.nA(2), n - 1);
end

function test_paired_against_palm(tc)
% the one-sample test of the differences with -ise (PALM): random draws
% (within Monte Carlo error), exhaustive (n = 10: equal), and with two
% covariates, one constant within pairs (centred) and one changing (its
% difference, not centred: b0 is the change at no change of it; equals
% fitlm's intercept), Freedman-Lane (PALM's default), intercept contrast
pf = reference_folder(tc, 'palm.m', 'PALM-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pf));
rs = RandStream('mrg32k3a', 'Seed', 35);
n = 24;  N = 10000;
y0 = randn(rs, n, 4);
age = 20 + 40 * rand(rs, n, 1);  vig = 0.5 + randn(rs, n, 1);   % vig: a change between the recordings, mean 0.5
y1 = y0 + 0.6 * randn(rs, n, 4) + 0.4 * vig;
y1(:, 1) = y1(:, 1) + 0.7;
d = y1 - y0;
for cov = [false, true]
    Z = [];  X = ones(n, 1);
    if cov, Z = [age, vig]; X = [X, age - mean(age), vig]; end %#ok<AGROW>   % the change not centred
    [R, D] = perm_paired_maxT(y1, y0, Z, struct('n_perm', N, 'seed', 5, 'n_boot', 0, 'centre', [true, false]));
    if cov                                         % b0 = the intercept of that model (fitlm)
        for j = 1:4
            m = fitlm(X(:, 2:end), d(:, j));
            verifyEqual(tc, R.diff(j), m.Coefficients.Estimate(1), 'RelTol', 1e-10);
        end
    end
    P = run_palm_files(tc, d, X, [1, zeros(1, size(X, 2) - 1)], N, [], [], '-ise');
    verifyEqual(tc, R.t, P.G, 'AbsTol', 1e-4, sprintf('covariates %d', cov));
    verifyEqual(tc, R.df, repmat(n - 1 - size(Z, 2), 4, 1));
    verifyEqual(tc, R.p_unc, P.p_unc, 'AbsTol', mc_tol(P.p_unc, N));
    verifyEqual(tc, single_step(D), P.p_fwe, 'AbsTol', mc_tol(P.p_fwe, N));
    verify_stepdown(tc, R, D);
end
m = 10;                                            % exhaustive: 2^10 patterns in both
[R, D] = perm_paired_maxT(y1(1:m, :), y0(1:m, :), [], struct('n_perm', 5000, 'seed', 5, 'n_boot', 0));
P = run_palm_files(tc, d(1:m, :), ones(m, 1), 1, 5000, [], [], '-ise');
verifyEqual(tc, R.p_unc, P.p_unc, 'AbsTol', 1e-4);
verifyEqual(tc, single_step(D), P.p_fwe, 'AbsTol', 1e-4);
verify_stepdown(tc, R, D);
end

function test_paired_t_equals_depsamplesT(tc)
% the paired t equals FieldTrip's ft_statfun_depsamplesT (units = subjects)
ft = fullfile(tc.TestData.S.toolboxes, 'fieldtrip-toolbox', 'statfun');
assumeTrue(tc, isfile(fullfile(ft, 'ft_statfun_depsamplesT.m')), 'FieldTrip statfun not found: skipped');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(ft));
rs = RandStream('mrg32k3a', 'Seed', 36);
n = 15;
y0 = randn(rs, n, 7);  y1 = y0 + 0.3 + randn(rs, n, 7);
R = perm_paired_maxT(y1, y0, [], struct('n_perm', 99, 'seed', 1, 'n_boot', 0));
cfg = struct('uvar', 1, 'ivar', 2);
design = [1:n, 1:n; ones(1, n), 2 * ones(1, n)];
[~, s] = evalc('ft_statfun_depsamplesT(cfg, [y1'', y0''], design)');
verifyEqual(tc, R.t, s.stat, 'RelTol', 1e-10);
end

function test_t_to_z_equals_palm_gtoz(tc)
pf = reference_folder(tc, 'palm_gtoz.m', 'PALM-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pf));
[t, df] = ndgrid([-12 -5 -2.1 -0.3 0 0.3 1.96 4 9 30], [2.5 7 19.3 60 400]);
verifyEqual(tc, t_to_z(t, df), palm_gtoz(t, 1, df), 'AbsTol', 1e-10);
verifyEqual(tc, t_to_z([-1.5 2 NaN], Inf), [-1.5 2 NaN], 'AbsTol', 1e-12);
end

function test_ancova_difference_equals_fitlm(tc)
rs = RandStream('mrg32k3a', 'Seed', 23);
n = 50;  isB = [false(22, 1); true(28, 1)];
age = 20 + 30 * rand(rs, n, 1);  sex = double(rand(rs, n, 1) > 0.5);
Y = 0.05 * age + 0.3 * sex + randn(rs, n, 3);
Y(isB, 1) = Y(isB, 1) + 0.8;
Y(3, 2) = NaN;                                              % a missing value in one column
R = perm_ancova_maxT(Y, isB, [age sex], struct('n_perm', 199, 'seed', 1, 'n_boot', 0));
for j = 1:3
    ok = ~isnan(Y(:, j));
    m = fitlm([double(isB(ok)), age(ok), sex(ok)], Y(ok, j));
    verifyEqual(tc, R.diff(j), m.Coefficients.Estimate(2), 'AbsTol', 1e-10);
    verifyEqual(tc, R.nA(j) + R.nB(j), nnz(ok));
end
end

function test_partial_r_equals_partialcorr(tc)
rs = RandStream('mrg32k3a', 'Seed', 24);
n = 40;
age = 20 + 30 * rand(rs, n, 1);  sex = double(rand(rs, n, 1) > 0.5);
x = 0.04 * age + randn(rs, n, 1);
Y = 0.03 * age + 0.5 * x .* [1 0 0.3] + randn(rs, n, 3);
Y(5, 3) = NaN;  x(9) = NaN;
for type = ["Pearson", "Spearman"]
    o = struct('n_perm', 99, 'seed', 1, 'type', char(type));
    R0 = perm_partial_corr_maxT(Y, x, [], o);
    R1 = perm_partial_corr_maxT(Y, x, [age sex], o);
    for j = 1:3
        ok = ~isnan(Y(:, j)) & ~isnan(x);
        verifyEqual(tc, R0.r(j), corr(Y(ok, j), x(ok), 'Type', char(type)), 'AbsTol', 1e-12);
        verifyEqual(tc, R1.r(j), partialcorr(Y(ok, j), x(ok), [age(ok) sex(ok)], 'Type', char(type)), ...
            'AbsTol', 1e-12, sprintf('%s partial r, column %d', type, j));
    end
end
end

function test_correlation_r_equals_permucorr(tc)
% r equals permucorr's; the p-values are those of the studentised slope
% (permucorr permutes r): checked below against the permutations redone
% one at a time
pt = reference_folder(tc, 'permucorr.m', 'PERMUTOOLS-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pt, 'IncludingSubfolders', true));
rs = RandStream('mrg32k3a', 'Seed', 25);
n = 36;  x = randn(rs, n, 1);
Y = randn(rs, n, 6) + x .* [0.6 0.3 0 0 0 0];
R = perm_partial_corr_maxT(Y, x, [], struct('n_perm', 99, 'seed', 3, 'type', 'Pearson'));
r1 = permucorr(repmat(x, 1, 6), Y, 'nperm', 99, 'correct', 0, 'seed', 4);
verifyEqual(tc, R.r, r1', 'AbsTol', 1e-12);
end

function test_hc3_t_equals_statsmodels(tc)
% statsmodels 0.14.5: OLS(y, X).fit(cov_type='HC3').tvalues[1] with X =
% [1 x] and [1 x age sex]; Spearman: the same on the ranks (scipy's
% rankdata, ties averaged as tiedrank)
x = [-0.8 -1.32 -0.25 0.42 1.14 0.11 -0.55 -0.78 0.75 1.63 0.27 -1.23 -0.96 1.6]';
age = [56 54 36 40 47 22 42 31 55 23 47 55 29 56]';
sex = [1 0 1 0 1 0 0 0 1 0 0 1 0 1]';
y = [-0.84 1.53 0.37 1.39 1.93 -0.11 0.84 0.34 2.96 -0.94 1.94 -0.52 0.07 0.72]';
o = struct('n_perm', 99, 'seed', 1, 'type', 'Pearson');
R0 = perm_partial_corr_maxT(y, x, [], o);
R1 = perm_partial_corr_maxT(y, x, [age sex], o);
o.type = 'Spearman';
R2 = perm_partial_corr_maxT(y, x, [age sex], o);
verifyEqual(tc, [R0.t_hc3, R1.t_hc3, R2.t_hc3], [0.5995348595349611, 0.9095807434206368, 0.7651971660525754], ...
    'AbsTol', 1e-10);
end

function test_hc3_t_against_statsmodels_itself(tc)
% three columns (one with a missing value), heteroscedastic, with and
% without covariates, against statsmodels run here
py = reference_python(tc, 'statsmodels.api');
tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
rs = RandStream('mrg32k3a', 'Seed', 41);
n = 40;  age = 20 + 30 * rand(rs, n, 1);  sex = double(rand(rs, n, 1) > 0.5);
x = 0.04 * age + randn(rs, n, 1);
Y = 0.03 * age + 0.4 * x .* [1 0 0.3] + (0.3 + abs(x)) .* randn(rs, n, 3);
Y(5, 3) = NaN;
o = struct('n_perm', 99, 'seed', 1, 'type', 'Pearson');
R0 = perm_partial_corr_maxT(Y, x, [], o);
R1 = perm_partial_corr_maxT(Y, x, [age sex], o);
t = [R0.t_hc3, R1.t_hc3];
writematrix([Y x age sex], fullfile(tmp, 'data.csv'));
fid = fopen(fullfile(tmp, 'hc3.py'), 'w');
fprintf(fid, '%s\n', 'import sys, numpy as np, statsmodels.api as sm', ...
    'd = np.loadtxt(sys.argv[1], delimiter=",")', ...
    'Y, x, age, sex = d[:, :3], d[:, 3], d[:, 4], d[:, 5]', ...
    'for k in range(2):', ...
    '    for j in range(3):', ...
    '        ok = ~np.isnan(Y[:, j])', ...
    '        X = np.column_stack([np.ones(ok.sum()), x[ok]] + ([age[ok], sex[ok]] if k else []))', ...
    '        print(repr(float(sm.OLS(Y[ok, j], X).fit(cov_type="HC3").tvalues[1])))');
fclose(fid);
[st, out] = system(sprintf('"%s" -I "%s" "%s"', py, fullfile(tmp, 'hc3.py'), fullfile(tmp, 'data.csv')));
verifyEqual(tc, st, 0, out);
ref = reshape(str2double(splitlines(strtrim(string(out)))), 3, 2);
verifyEqual(tc, t, ref, 'AbsTol', 1e-10);
end

function test_correlation_permutations_brute_force(tc)
% perm_partial_corr_maxT's permutation statistics, p_unc and p_maxT against
% the permutations redone one at a time: the score's fitted values on
% [1 z] plus its residuals permuted (the column's subjects following the
% permutation's cycles), the full model [1 x* z] refitted, its HC3
% sandwich (X'X)^-1 X' diag(e.^2 ./ (1 - h).^2) X (X'X)^-1, t to z on N - 3
rs = RandStream('mrg32k3a', 'Seed', 43);
n = 25;  z = randn(rs, n, 1);  x = 0.5 * z + randn(rs, n, 1);
Y = 0.3 * x + (0.5 + abs(x)) .* randn(rs, n, 3);
Y(4, 2) = NaN;  Y([7 19], 3) = NaN;
o = struct('n_perm', 300, 'seed', 9, 'type', 'Pearson');
[R, D] = perm_partial_corr_maxT(Y, x, z, o);
rp = RandStream('mrg32k3a', 'Seed', o.seed);
[~, P] = sort(rand(rp, n, o.n_perm), 1);
Zb = nan(o.n_perm, 3);  z0 = nan(1, 3);
for j = 1:3
    keep = find(~isnan(Y(:, j)));
    m = numel(keep);
    y = Y(keep, j);  Z1 = [ones(m, 1), z(keep)];
    fx = Z1 * (Z1 \ x(keep));  rx = x(keep) - fx;
    z0(j) = t_to_z(sandwich_t(y, [ones(m, 1), x(keep), z(keep)]), m - 3);
    for p = 1:o.n_perm
        ord = zeros(m, 1);
        for k = 1:m                                 % where the permutation sends keep(k), skipping left-out subjects
            to = P(keep(k), p);
            while ~ismember(to, keep), to = P(to, p); end
            ord(k) = find(keep == to);
        end
        Zb(p, j) = t_to_z(sandwich_t(y, [ones(m, 1), fx + rx(ord), z(keep)]), m - 3);
    end
end
verifyEqual(tc, D.t_obs, z0, 'AbsTol', 1e-9);
verifyEqual(tc, D.T, Zb, 'AbsTol', 1e-8);
for j = 1:3
    verifyEqual(tc, R.p_unc(j), (1 + sum(abs(Zb(:, j)) >= abs(z0(j)) * (1 - 1e-10))) / (o.n_perm + 1), 'AbsTol', 1e-12);
end
verifyEqual(tc, R.p_maxT, closed_testing(z0, Zb)', 'AbsTol', 1e-12);
end

function test_wild_bootstrap_brute_force(tc)
% the wild bootstrap's draws, p_unc and p_maxT against the draws redone one
% at a time: y* = the fit of y on [1 z] + its residuals times the draw's
% Rademacher signs (the same random numbers: rand > 0.5), the full model
% [1 x z] refitted, the textbook HC3 sandwich, t to z on N - 3
rs = RandStream('mrg32k3a', 'Seed', 44);
n = 22;  z = randn(rs, n, 1);  x = 0.5 * z + randn(rs, n, 1);
Y = 0.3 * x + (0.5 + abs(x)) .* randn(rs, n, 3);
Y(4, 2) = NaN;  Y([7 19], 3) = NaN;
o = struct('n_perm', 300, 'seed', 9, 'type', 'Pearson', 'method', 'wild_bootstrap');
[R, D] = perm_partial_corr_maxT(Y, x, z, o);
rv = RandStream('mrg32k3a', 'Seed', o.seed);
V = 2 * (rand(rv, n, o.n_perm) > 0.5) - 1;
Zb = nan(o.n_perm, 3);  z0 = nan(1, 3);
for j = 1:3
    keep = ~isnan(Y(:, j));
    m = nnz(keep);
    y = Y(keep, j);  Z1 = [ones(m, 1), z(keep)];  X = [ones(m, 1), x(keep), z(keep)];
    f0 = Z1 * (Z1 \ y);  u0 = y - f0;
    z0(j) = t_to_z(sandwich_t(y, X), m - 3);
    for b = 1:o.n_perm
        Zb(b, j) = t_to_z(sandwich_t(f0 + u0 .* V(keep, b), X), m - 3);
    end
end
verifyEqual(tc, D.t_obs, z0, 'AbsTol', 1e-9);
verifyEqual(tc, D.T, Zb, 'AbsTol', 1e-8);
for j = 1:3
    verifyEqual(tc, R.p_unc(j), (1 + sum(abs(Zb(:, j)) >= abs(z0(j)) * (1 - 1e-10))) / (o.n_perm + 1), 'AbsTol', 1e-12);
end
verifyEqual(tc, R.p_maxT, closed_testing(z0, Zb)', 'AbsTol', 1e-12);
end

function test_wild_bootstrap_against_wildboottest(tc)
% p against wildboottest 0.3.2's WildboottestHC (Rademacher, null imposed,
% type 11: HC1 statistic, residuals unchanged) on three heteroscedastic
% columns with a covariate, 20,000 draws each: within Monte Carlo error;
% with .se 'HC0' (the p of an HC1 statistic is that of HC0, a constant
% factor apart), whose t times sqrt((N - k) / (N - 1)) is wildboottest's t
py = reference_python(tc, 'wildboottest.wildboottest');
tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
rs = RandStream('mrg32k3a', 'Seed', 45);
n = 30;  age = 20 + 30 * rand(rs, n, 1);  x = 0.03 * age + randn(rs, n, 1);
Y = 0.02 * age + [0.5 0.25 0] .* x + (0.3 + abs(x)) .* randn(rs, n, 3);
N = 20000;
R = perm_partial_corr_maxT(Y, x, age, struct('n_perm', N, 'seed', 5, 'type', 'Pearson', ...
    'method', 'wild_bootstrap', 'se', 'HC0'));
writematrix([Y x age], fullfile(tmp, 'data.csv'));
fid = fopen(fullfile(tmp, 'wb.py'), 'w');
fprintf(fid, '%s\n', 'import sys, numpy as np', 'from wildboottest.wildboottest import WildboottestHC', ...
    'd = np.loadtxt(sys.argv[1], delimiter=",")', ...
    'X = np.column_stack([np.ones(d.shape[0]), d[:, 3], d[:, 4]])', ...
    'for j in range(3):', ...
    '    wb = WildboottestHC(X=X, Y=d[:, j], R=np.array([0, 1, 0]), r=0, B=int(sys.argv[2]), seed=11 + j)', ...
    '    wb.get_adjustments(bootstrap_type="11")', ...
    '    wb.get_uhat(impose_null=True)', ...
    '    wb.get_tboot(weights_type="rademacher")', ...
    '    wb.get_tstat()', ...
    '    wb.get_pvalue(pval_type="two-tailed")', ...
    '    print(float(np.ravel(wb.pvalue)[0]), float(np.ravel(wb.t_stat)[0]))');
fclose(fid);
[st, out] = system(sprintf('"%s" -I "%s" "%s" %d', py, fullfile(tmp, 'wb.py'), fullfile(tmp, 'data.csv'), N));
verifyEqual(tc, st, 0, out);
ref = reshape(str2double(split(strtrim(string(out)))), 2, 3)';
verifyEqual(tc, R.t_hc3 * sqrt((n - 3) / (n - 1)), ref(:, 2), 'AbsTol', 1e-10);
verifyEqual(tc, R.p_unc, ref(:, 1), 'AbsTol', mc_tol(ref(:, 1), N));
end

function t = sandwich_t(y, X)
% t of the coefficient of column 2, HC3 (MacKinnon & White 1985)
B = inv(X' * X);
e = y - X * (B * X' * y);
h = sum((X * B) .* X, 2);
V = B * X' * diag(e .^ 2 ./ (1 - h) .^ 2) * X * B;
b = B * X' * y;
t = b(2) / sqrt(V(2, 2));
end

function test_adjusted_g_equals_fitlm(tc)
% with covariates g = J b1 / s_pooled (fitlm's group coefficient over the
% pooled within-group SD of the raw values, the J of hedges_g): hedges_g
% times fitlm's b1 over the raw difference of the means; g_unadjusted =
% hedges_g of the raw values; without covariates g = g_unadjusted; the CIs
% bracket g
rs = RandStream('mrg32k3a', 'Seed', 27);
n = 44;  isB = [false(20, 1); true(24, 1)];
age = 20 + 30 * rand(rs, n, 1);  sex = double(rand(rs, n, 1) > 0.5);
Y = 0.05 * age + 0.3 * sex + randn(rs, n, 2);
Y(isB, 1) = Y(isB, 1) + 0.9;
Y(6, 2) = NaN;
R = perm_ancova_maxT(Y, isB, [age sex], struct('n_perm', 99, 'seed', 1, 'n_boot', 500));
for j = 1:2
    ok = ~isnan(Y(:, j));
    m = fitlm([double(isB(ok)), age(ok), sex(ok)], Y(ok, j));
    gu = hedges_g(Y(ok & isB, j), Y(ok & ~isB, j));
    raw = mean(Y(ok & isB, j)) - mean(Y(ok & ~isB, j));
    verifyEqual(tc, R.g(j), gu * m.Coefficients.Estimate(2) / raw, 'RelTol', 1e-10);
    verifyEqual(tc, R.g_unadjusted(j), gu, 'RelTol', 1e-12);
    verifyTrue(tc, R.g_ci_low(j) < R.g(j) && R.g(j) < R.g_ci_high(j));
    verifyTrue(tc, R.g_unadjusted_ci_low(j) < R.g_unadjusted(j) && R.g_unadjusted(j) < R.g_unadjusted_ci_high(j));
end
R0 = perm_ancova_maxT(Y, isB, [], struct('n_perm', 99, 'seed', 1, 'n_boot', 200));
verifyEqual(tc, [R0.g, R0.g_ci_low, R0.g_ci_high], [R0.g_unadjusted, R0.g_unadjusted_ci_low, R0.g_unadjusted_ci_high]);
end

function test_hedges_g_equals_booteffectsize(tc)
pt = reference_folder(tc, 'booteffectsize.m', 'PERMUTOOLS-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pt, 'IncludingSubfolders', true));
rs = RandStream('mrg32k3a', 'Seed', 26);
for n = [3 5 12 40]
    a = randn(rs, n, 1);  b = 0.7 + 1.5 * randn(rs, n + 2, 1);
    d = booteffectsize(b, a, 'paired', 0, 'effect', 'cohen', 'vartype', 'equal', 'correct', 1);
    verifyEqual(tc, hedges_g(b, a), d, 'RelTol', 1e-12, sprintf('n = %d', n));
end
isB = [false(15, 1); true(17, 1)];
Y = randn(rs, 32, 2);  Y(isB, 1) = Y(isB, 1) + 1;
R = perm_ancova_maxT(Y, isB, [], struct('n_perm', 99, 'seed', 1, 'n_boot', 0));
d = booteffectsize(Y(isB, :), Y(~isB, :), 'paired', 0, 'effect', 'cohen', 'vartype', 'equal', 'correct', 1);
verifyEqual(tc, R.g, d', 'RelTol', 1e-12, 'perm_ancova_maxT''s g: B - A');
end

function test_bca_interval_equals_bootci(tc)
% bca_interval gives MATLAB's bootci 'bca' interval from the same
% resamples (bootstrp after the same seed) and jackknife values (jackknife):
% a skewed statistic, a mean, and a median with ties (bias correction from
% the share equal to the statistic); 90% and 95%. When every jackknife
% value is the same (a median of 15 integers), the acceleration is 0 and
% the interval is bootci's bias-corrected percentile ('cper'); bootci
% 'bca' then takes the rounding of their mean (1 ulp) for an acceleration
% of -1 / (6 sqrt(n))
rs = RandStream('mrg32k3a', 'Seed', 31);
x = exp(randn(rs, 25, 1));
y = [1 1 2 2 2 3 3 3 4 4 4 5 6 6 6 7]';           % median 3.5; jackknife values 3 and 4
cases = {@skewness, x; @median, y; @mean, x};
verifyGreaterThan(tc, numel(unique(jackknife(@median, y))), 1);
verifyGreaterThan(tc, mean(bootstrp(999, @median, y) == median(y)), 0.05);   % ties with the statistic
for k = 1:size(cases, 1)
    f = cases{k, 1};  d = cases{k, 2};
    for alpha = [0.05, 0.1]
        rng(40 + k, 'twister');
        ci = bootci(999, {f, d}, 'Type', 'bca', 'Alpha', alpha);
        rng(40 + k, 'twister');
        b = bootstrp(999, f, d);
        [lo, hi] = bca_interval(f(d), b, jackknife(f, d), alpha);
        verifyEqual(tc, [lo, hi], ci(:)', 'AbsTol', 1e-12, sprintf('%s, alpha %g', func2str(f), alpha));
        [lo1, hi1] = bca_interval(f(d), b, jackknife(f, d), alpha, ones(size(d)));   % one stratum: the same
        verifyEqual(tc, [lo1, hi1], [lo, hi], 'AbsTol', 1e-15);
    end
end
y15 = [1 2 2 3 3 3 3 3 3 3 4 4 5 6 6]';          % every jackknife median 3
j = jackknife(@median, y15);
verifyEqual(tc, numel(unique(j)), 1);
rng(45, 'twister');
ci = bootci(999, {@median, y15}, 'Type', 'cper');
rng(45, 'twister');
[lo, hi] = bca_interval(median(y15), bootstrp(999, @median, y15), j);
verifyEqual(tc, [lo, hi], ci(:)', 'AbsTol', 1e-12);
end

function test_bca_interval_strata(tc)
% two groups resampled separately (strata): the acceleration is the
% skewness / 6 of the statistic's linear approximation (Davison and
% Hinkley 1997), each term (n_g - 1) / n_g (group mean of jstat - jstat):
% for the difference of two means, exactly the empirical influence values
% over n_g, (mean(a) - a_i) / n_a and (b_i - mean(b)) / n_b; perm_ancova_maxT's
% unadjusted g interval is bca_interval with the two groups as strata
rs = RandStream('mrg32k3a', 'Seed', 32);
a = exp(randn(rs, 10, 1));  b = 1 + exp(randn(rs, 30, 1));
stat = mean(b) - mean(a);
bs = zeros(2000, 1);
for i = 1:2000
    bs(i) = mean(b(randi(rs, 30, 30, 1))) - mean(a(randi(rs, 10, 10, 1)));
end
ja = arrayfun(@(i) mean(b) - mean(a([1:i - 1, i + 1:10])), (1:10)');
jb = arrayfun(@(i) mean(b([1:i - 1, i + 1:30])) - mean(a), (1:30)');
[lo, hi] = bca_interval(stat, bs, [ja; jb], 0.05, [ones(10, 1); 2 * ones(30, 1)]);
l = [(mean(a) - a) / 10; (b - mean(b)) / 30];
acc = sum(l .^ 3) / (6 * sum(l .^ 2) ^ 1.5);
z0 = norminv(mean(bs < stat) + mean(bs == stat) / 2);
z = norminv(0.025) * [1, -1];
q = prctile(bs, 100 * normcdf(z0 + (z0 + z) ./ (1 - acc * (z0 + z))));
verifyEqual(tc, [lo, hi], q, 'AbsTol', 1e-12);
[lo0, hi0] = bca_interval(stat, bs, [ja; jb]);                    % pooled: another acceleration
verifyGreaterThan(tc, abs(lo0 - lo) + abs(hi0 - hi), 1e-6);
% perm_ancova_maxT: the CI of g without covariates from the same resamples
isB = [false(10, 1); true(30, 1)];
R = perm_ancova_maxT([a; b], isB, [], struct('n_perm', 99, 'seed', 1, 'n_boot', 300));
r2 = RandStream('mrg32k3a', 'Seed', 1 + 1);                          % opts.seed + the column
gb = zeros(300, 1);
for i = 1:300
    ia = randi(r2, 10, 10, 1);  ib = randi(r2, 30, 30, 1);            % group A drawn first
    gb(i) = hedges_g(b(ib), a(ia));
end
gj = [arrayfun(@(i) hedges_g(b, a([1:i - 1, i + 1:10])), (1:10)'); arrayfun(@(i) hedges_g(b([1:i - 1, i + 1:30]), a), (1:30)')];
[glo, ghi] = bca_interval(hedges_g(b, a), gb, gj, 0.05, [ones(10, 1); 2 * ones(30, 1)]);
verifyEqual(tc, [R.g_ci_low, R.g_ci_high], [glo, ghi], 'AbsTol', 1e-12);
end

function test_nct_g_interval_equals_scipy(tc)
% nct_g_interval, the noncentral t interval of Hedges' g (Steiger and
% Fouladi 1997): limits computed with scipy 1.15.3 (scipy.stats.nct.cdf
% solved by brentq for the noncentralities, times J / sqrt(nA nB / (nA + nB)))
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
    'tools', 'validation')));
cases = [0.5 20 20 -0.120887167667 1.114538251178
         0.8 10 30 0.071078315057 1.519050452514
         0 30 30 -0.499483550148 0.499483550148
         -1.2 12 9 -2.099033093641 -0.274912708232];
for k = 1:size(cases, 1)
    [lo, hi] = nct_g_interval(cases(k, 1), cases(k, 2), cases(k, 3));
    verifyEqual(tc, [lo, hi], cases(k, 4:5), 'AbsTol', 1e-8, sprintf('case %d', k));
end
[lo, hi] = nct_g_interval(NaN, 10, 10);
verifyTrue(tc, isnan(lo) && isnan(hi));
end

function test_duration_checks_against_ranksum(tc)
assumeNotEmpty(tc, which('duration_rank_summary'), 'no states in this pipeline');
pt = reference_folder(tc, 'booteffectsize.m', 'PERMUTOOLS-master');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(pt, 'IncludingSubfolders', true));
rs = RandStream('mrg32k3a', 'Seed', 28);
inA = [true(8, 1); false(9, 1)];
for shift = [0 0.6 1.2]
    dur = exp(randn(rs, 17, 1) * 0.3) + shift * inA;
    cov = rand(rs, 17, 1);
    R = duration_rank_summary(dur, cov, inA, [], struct('n_perm', 20000, 'seed', 5, 'outlier_iqr', 3));
    p = ranksum(dur(inA), dur(~inA), 'method', 'exact');
    verifyEqual(tc, R.rank_p, p, 'AbsTol', 0.02, sprintf('shift %g: permutation p against the exact rank sum p', shift));
    d = booteffectsize(dur(inA), dur(~inA), 'paired', 0, 'effect', 'cliff');
    verifyEqual(tc, R.cliff_delta, d, 'AbsTol', 1e-12);
    verifyEqual(tc, R.hl_shift, median(dur(inA) - dur(~inA)', 'all'), 'AbsTol', 1e-12);
end
end

function test_adjusted_rand_equals_rand_index(tc)
ri = reference_folder(tc, 'rand_index.m', 'ClusteringPD-main');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(ri));
% k_stability's adjusted_rand is a local function: copied, unchanged, to a temporary file
ks = fullfile(stage_folder(tc.TestData.root, 'Dynamic connectivity'), 'fun', 'Clustering', 'k_stability.m');
assumeTrue(tc, isfile(ks), 'no states in this pipeline');
src = fileread(ks);
i = strfind(src, 'function a = adjusted_rand(x, y)');
verifyNumElements(tc, i, 1);
rest = src(i:end);
e = strfind(rest, [newline 'function ']);                   % up to the next local function, if any
if ~isempty(e), rest = rest(1:e(1)); end
tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
fid = fopen(fullfile(tmp, 'adjusted_rand.m'), 'w');  fwrite(fid, rest);  fclose(fid);
tc.applyFixture(matlab.unittest.fixtures.PathFixture(tmp));
rs = RandStream('mrg32k3a', 'Seed', 27);
for k = 1:20
    n = 50 + 10 * k;
    x = randi(rs, 2 + mod(k, 5), n, 1);
    y = x;  flip = rand(rs, n, 1) < k / 25;
    y(flip) = randi(rs, 3 + mod(k, 4), nnz(flip), 1);       % from identical to unrelated
    verifyEqual(tc, adjusted_rand(x, y), rand_index(x, y, 'adjusted'), 'AbsTol', 1e-12, sprintf('case %d', k));
end
verifyEqual(tc, adjusted_rand([1 1 2 2 3 3], [5 5 7 7 9 9]), 1, 'AbsTol', 1e-12);   % relabelled: identical
end

function test_stepdown_maxT_equals_closed_testing(tc)
% stepdown_maxT (Westfall & Young 1993) equals the closed
% testing (Marcus, Peritz & Gabriel 1976) of the max-T tests of every
% subset of the tests, on the same draws: p_j = the largest over the subsets
% holding j of (1 + #{draws: max over the subset >= its largest |z|}) /
% (B + 1); correlated columns, a tie, a test not done and a draw with a
% missing value. Its smallest p is the single-step max-T p, and no p is
% above the single-step p of its test
rs = RandStream('mrg32k3a', 'Seed', 61);
K = 7;  B = 499;
L = chol(0.5 * ones(K) + 0.5 * eye(K))';
for rep = 1:3
    Z = (L * randn(rs, K, B))';
    z = randn(rs, 1, K) + [3 2 0 0 1 0 1.5] * rep / 2;
    z(4) = z(3);                                     % a tie
    if rep == 3, z(5) = NaN;  Z(10, 2) = NaN; end    % a test not done, a draw without a value
    p = stepdown_maxT(z, Z);
    verifyEqual(tc, p, closed_testing(z, Z), 'AbsTol', 1e-12);
    ss = single_step(struct('t_obs', z, 'T', Z))';
    v = ~isnan(z);
    verifyEqual(tc, isnan(p), ~v);
    verifyLessThanOrEqual(tc, p(v), ss(v) + 1e-12);
    verifyEqual(tc, min(p), min(ss), 'AbsTol', 1e-12);
    verifyEqual(tc, p(3), p(4));                     % tied |z|, tied p
end
verifyEqual(tc, stepdown_maxT(nan(1, 3), randn(rs, 9, 3)), nan(1, 3));
end

function p = closed_testing(z, Z)
% the closed testing of the max-T tests of every subset of the tests (z: 1
% x K |statistic|, NaN = not done; Z: draws x K), each subset's p counted
% as stepdown_maxT counts (the data as one draw, relative tolerance 1e-10)
v = find(~isnan(z));
m = numel(v);  B = size(Z, 1);
p = nan(1, numel(z));  p(v) = 0;
for mask = 1:2 ^ m - 1
    I = v(logical(bitget(mask, 1:m)));
    pI = (1 + sum(max(abs(Z(:, I)), [], 2) >= max(abs(z(I))) * (1 - 1e-10))) / (B + 1);
    p(I) = max(p(I), pI);
end
end

function p = single_step(D)
% the single-step max-T p of every test from the null of D (t_obs, T: z
% values, as perm_ancova_maxT, perm_paired_maxT and perm_partial_corr_maxT
% give them): the references' family-wise p (PALM's fwep, PERMUTOOLS' max
% correction), one per column
z = abs(D.t_obs(:))';
mx = max(abs(D.T(:, ~isnan(z))), [], 2);
p = (1 + sum(mx >= z * (1 - 1e-10), 1)) / (size(D.T, 1) + 1);
p(isnan(z)) = NaN;
p = p(:);
end

function verify_stepdown(tc, R, D)
% p_maxT is the step-down max-T of the null of D, never above its
% single-step p, the smallest equal to it
verifyEqual(tc, R.p_maxT', stepdown_maxT(abs(D.t_obs), abs(D.T)), 'AbsTol', 1e-12);
ss = single_step(D);
v = ~isnan(ss);
verifyLessThanOrEqual(tc, R.p_maxT(v), ss(v) + 1e-12);
verifyEqual(tc, min(R.p_maxT), min(ss), 'AbsTol', 1e-12);
end

function py = reference_python(tc, module)
% the Python of <toolboxes>/python-references (a virtual environment made
% for these tests), else python3, when it imports MODULE
py = fullfile(tc.TestData.S.toolboxes, 'python-references', 'bin', 'python');
if ~isfile(py), py = 'python3'; end
[st, ~] = system(sprintf('"%s" -I -c "import %s"', py, module));
assumeEqual(tc, st, 0, sprintf('Python with %s not found: reference check skipped', module));
end

function folder = reference_folder(tc, file, repo)
% the folder of a reference function: on the path, or under <toolboxes>/GitHub resources/<repo>
w = which(file);
if ~isempty(w), folder = fileparts(w); return; end
folder = '';
base = fullfile(tc.TestData.S.toolboxes, 'GitHub resources', repo);
if isfolder(base)
    d = dir(fullfile(base, '**', file));
    d = d(~contains({d.folder}, {'octave', 'test'}));
    if ~isempty(d), folder = d(1).folder; end
end
assumeNotEmpty(tc, folder, sprintf('%s (%s) not found: reference check skipped', file, repo));
end

function P = run_palm(tc, Y, X, isB, N, varargin)
% PALM (the downloaded copy) on CSV files: the contrast of the group column,
% the two groups as variance groups (so its v statistic), -twotail,
% -savedof; PALM's defaults otherwise (Freedman-Lane, Ridgway partitioning,
% permutations); varargin: more options (e.g. '-ise', sign flips only)
d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
writematrix(Y, fullfile(d, 'y.csv'));
writematrix(X, fullfile(d, 'x.csv'));
writematrix([0, 1, zeros(1, size(X, 2) - 2)], fullfile(d, 'c.csv'));
writematrix(1 + double(isB), fullfile(d, 'vg.csv'));
o = fullfile(d, 'r'); %#ok<NASGU>
p0 = path;  restore = onCleanup(@() path(p0)); %#ok<NASGU>   % palm adds its own folders
evalc(['palm(''-i'', fullfile(d, ''y.csv''), ''-d'', fullfile(d, ''x.csv''), ''-t'', fullfile(d, ''c.csv''), ', ...
       '''-vg'', fullfile(d, ''vg.csv''), ''-n'', N, ''-twotail'', ''-savedof'', ''-o'', o, ''-seed'', 11, ''-quiet'', ', ...
       'varargin{:})']);
rd = @(suffix) readmatrix(fullfile(d, ['r_dat_vstat' suffix]));
P.G = reshape(rd('.csv'), [], 1);
P.p_unc = reshape(rd('_uncp.csv'), [], 1);
P.p_fwe = reshape(rd('_fwep.csv'), [], 1);
if isfile(fullfile(d, 'r_dat_vstat_dof.csv'))           % one df per column
    P.df = reshape(rd('_dof.csv'), [], 1);
else                                                    % one column: df1 and df2 in a text file
    v = readmatrix(fullfile(d, 'r_dat_vstat_dof.txt'), 'FileType', 'text');
    P.df = v(end);
end
end

function P = run_palm_files(tc, Y, X, c, N, vg, eb, varargin)
% PALM on CSV files with a given contrast c, optional variance groups vg
% and exchangeability blocks eb (one column: permutations within blocks),
% -twotail, -savedof; the statistic read is PALM's v (with variance groups)
% or t (one variance group)
d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
writematrix(Y, fullfile(d, 'y.csv'));
writematrix(X, fullfile(d, 'x.csv'));
writematrix(c, fullfile(d, 'c.csv'));
args = {'-i', fullfile(d, 'y.csv'), '-d', fullfile(d, 'x.csv'), '-t', fullfile(d, 'c.csv'), '-n', N, ...
    '-twotail', '-savedof', '-o', fullfile(d, 'r'), '-seed', 11, '-quiet'};
if ~isempty(vg), writematrix(vg(:), fullfile(d, 'vg.csv')); args = [args, {'-vg', fullfile(d, 'vg.csv')}]; end
if ~isempty(eb), writematrix(eb(:), fullfile(d, 'eb.csv')); args = [args, {'-eb', fullfile(d, 'eb.csv')}]; end
args = [args, varargin];
p0 = path;  restore = onCleanup(@() path(p0)); %#ok<NASGU>   % palm adds its own folders
evalc('palm(args{:})');
stat = 'vstat';
if ~isfile(fullfile(d, 'r_dat_vstat.csv')), stat = 'tstat'; end
rd = @(suffix) readmatrix(fullfile(d, ['r_dat_' stat suffix]));
P.G = reshape(rd('.csv'), [], 1);
P.p_unc = reshape(rd('_uncp.csv'), [], 1);
P.p_fwe = reshape(rd('_fwep.csv'), [], 1);
if isfile(fullfile(d, ['r_dat_' stat '_dof.csv']))
    P.df = reshape(rd('_dof.csv'), [], 1);
else
    v = readmatrix(fullfile(d, ['r_dat_' stat '_dof.txt']), 'FileType', 'text');
    P.df = v(end);
end
end

function tol = mc_tol(p, N)
% 4.5 SD of the difference of two Monte Carlo estimates of p (N permutations
% each), plus PALM's rounding to 4 decimals; p kept 3 permutations away from
% 0 and 1, where the SD of a count of a few permutations is not near 0
p = min(max(p(:), 3 / N), 1 - 3 / N);
tol = 4.5 * sqrt(2 * p .* (1 - p) / N) + 1e-4;
end
