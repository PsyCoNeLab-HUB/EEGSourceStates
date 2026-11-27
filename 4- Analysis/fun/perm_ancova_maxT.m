function [R, D] = perm_ancova_maxT(Y, isB, Z, opts)
%PERM_ANCOVA_MAXT Two-group permutation test per column (Welch t or Welch-type ANCOVA), max-statistic across columns.
%   R = perm_ancova_maxT(Y, isB, Z, opts)
%   [R, D] = perm_ancova_maxT(...) also returns the permutation statistics,
%   for a cluster test over the columns (cluster_perm_test) and the family
%   test: D.t_obs (1 x K) and D.T (n_perm x K, the same permutations in
%   every column) are z values (below), D.df (1 x K) Inf (NaN when not
%   tested), so their users read them as normal deviates
%   Y     n x K outcome (one column per state; NaN = missing for that state)
%   isB   n x 1 logical, the group whose difference is reported: effects are
%         (isB) - (~isB)
%   Z     n x q covariates ([] for none)
%   opts  .n_perm, .seed, .n_boot (bootstrap of the effect sizes; 0 = no CI),
%         .null: 'permutation' (default) or 'sign_flip' (the pipeline
%         passes S.group_test), below; .blocks (optional, n x 1 labels,
%         [] = none): exchangeability blocks (S.exchangeability_blocks,
%         e.g. the site or dataset of each subject), below
%
%   Without covariates: Welch t; group labels are permuted.
%   With covariates: ANCOVA y = b0 + b1*group + Z*c (both groups in one
%   model), b1 tested with the Welch-type G statistic (welch_G: each
%   group's residual variance estimated on its own; the pooled-variance t
%   is liberal when the groups differ in size and variance);
%   Freedman-Lane permutation: residuals of the reduced model y ~ Z are
%   permuted and the full model refitted.
%   opts.null = 'sign_flip': the residuals of the reduced model (y ~ 1
%   without covariates) are multiplied by random signs, one per subject and
%   draw, instead of permuted, and the full model refitted (Freedman-Lane
%   with sign flipping: PALM's -ise, independent and symmetric errors;
%   Winkler et al. 2014, NeuroImage 92:381, Table 2 and section "Sign
%   flipping"). Each subject keeps its own residual, so a group whose
%   values spread more keeps its spread in every draw: with symmetric
%   values the null stays near alpha when the groups differ in size and
%   spread, where permutations, which need exchangeable subjects, reject
%   too often over many correlated columns (docs/validation.md, "Sign
%   flips and permutations under the null"). With skewed values (as
%   connectivity edges are) the sign flips' symmetric null is wrong, and
%   with unequal groups they can reject more often than permutations,
%   which stay exact when the groups differ only in their mean. 2^n sign
%   patterns (half of them mirror images: the same |z|).
%   The statistic of the data and of every permutation is converted to z
%   with its own Aspin-Welch (Welch-Satterthwaite without covariates)
%   degrees of freedom (welch_G, t_to_z) before the p-values are counted,
%   as PALM does for its v statistic (Winkler et al. 2014, NeuroImage
%   92:381; palm_core.m: fastv, then palm_gtoz, lines 1579 and 1603-1605
%   with -twotail): the degrees of freedom change with the variances of
%   each permutation and with the column's subjects, so the raw statistic
%   is not on one scale across permutations or columns, its z is (the
%   maximum of the raw t or G would give columns with fewer subjects more
%   weight). tests/test_reference_statistics
%   compares G, df, p_unc and p_maxT with PALM itself.
%   Missing values are dropped per column. Every column uses the same
%   random permutation of the n subjects, restricted to its own subjects by
%   following the permutation's cycles (identical for columns without
%   missing values), so the max-statistic distribution is the joint one.
%   Exchangeability blocks (opts.blocks; Winkler et al. 2014, sections
%   "Exchangeability blocks" and "Variance groups"; PALM's -eb, within
%   blocks, with -vg): subjects are permuted only within their block (each
%   draw permutes every block on its own; sign flips are per subject
%   anyway), and the statistic is the Welch-type G (welch_G) with one
%   variance group per compared group and block (variance groups crossed
%   with the blocks, as PALM's -vg file), also without covariates: a site
%   whose values spread more does not lend its spread to the others, and
%   no permutation moves a subject to another site. A group and block
%   cell with fewer than 2 subjects of a column leaves that column
%   untested (its variance undefined). tests/test_reference_statistics
%   compares G, df, p_unc and p_maxT with PALM -eb -vg.
%   An undefined statistic (fewer than 2 subjects per group, no variance, a
%   rank-deficient design, or a model that fits the outcome perfectly:
%   residual sum of squares <= 1e-12 times the total, as when the outcome
%   is one of its own covariates) gives NaN, never a p-value.
%
%   R (table, one row per column): nA, nB, meanA, meanB, sdA, sdB (the
%   raw values of the column's subjects), diff (B - A, or
%   the adjusted difference b1), t (Welch t, or G with covariates), df (its
%   Welch-Satterthwaite or Aspin-Welch degrees of freedom), p_unc, p_maxT
%   (FWER across the K columns: step-down max-T on |z|, stepdown_maxT;
%   the most significant column against the largest |z| of each
%   permutation, each next one against the largest over the columns not
%   more significant),
%   g, g_ci_low, g_ci_high: the effect size of the difference tested, on
%   the subjects of the test, with a bias-corrected and accelerated (BCa)
%   bootstrap CI (n_boot resamples within each group; bca_interval, as
%   MATLAB's bootci, the acceleration from the jackknife over the
%   subjects; in groups of 10-30 the percentile CI covered 90-95%, BCa
%   93-96%: docs/validation.md). Without covariates Hedges' g of the
%   values (hedges_g). With covariates the adjusted difference b1 over the
%   pooled within-group SD of the raw values, times Hedges' exact J on
%   nA + nB - 2 degrees of freedom: the effect size of the What Works
%   Clearinghouse Procedures and Standards Handbook 5.0 (2022, appendix E:
%   covariate-adjusted difference, unadjusted SD; its small-sample factor
%   1 - 3/(4N - 9) approximates J), on the scale of the unadjusted g. Over
%   the residual SD of the ANCOVA instead it would grow without bound as
%   the covariates explain more of the feature. Each resample refits the
%   model (a resample in which the model is rank deficient is left out; no
%   CI when more than half are).
%   g_unadjusted, g_unadjusted_ci_low, g_unadjusted_ci_high: Hedges' g of
%   the raw values and its CI (the same resamples), equal to g without
%   covariates.

[n, K] = size(Y);
if nargin < 3, Z = []; end
isB = logical(isB(:));
rs = RandStream('mrg32k3a', 'Seed', opts.seed);
flip = isfield(opts, 'null') && strcmpi(opts.null, 'sign_flip');
blocks = [];
if isfield(opts, 'blocks') && ~isempty(opts.blocks)
    [~, ~, blocks] = unique(opts.blocks(:));      % block labels -> 1..number of blocks
    if numel(blocks) ~= n, error('perm_ancova_maxT:blocks', 'opts.blocks needs one label per subject'); end
end
if flip
    F = 2 * (rand(rs, n, opts.n_perm) > 0.5) - 1;   % one sign per subject and draw, the same in every column
elseif isempty(blocks)
    [~, P] = sort(rand(rs, n, opts.n_perm), 1);   % one permutation of all subjects per column of P
else
    P = block_permutations(rand(rs, n, opts.n_perm), blocks);   % within each block
end
vg = [];
if ~isempty(blocks), vg = 2 * blocks - 1 + double(isB); end   % variance groups: compared group x block

t_obs = nan(1, K);  dfw = nan(1, K);  Zp = nan(opts.n_perm, K);
nA = zeros(1, K); nB = nA; mA = nan(1, K); mB = mA; sA = mA; sB = mA; dif = mA; g = mA; glo = mA; ghi = mA;
gu = mA; gulo = mA; guhi = mA;
for j = 1:K
    ok = ~isnan(Y(:, j));
    if ~isempty(Z), ok = ok & all(~isnan(Z), 2); end
    y = Y(ok, j);  b = isB(ok);
    nA(j) = nnz(~b);  nB(j) = nnz(b);
    if nA(j) < 2 || nB(j) < 2 || numel(y) < size(Z, 2) + 4, continue; end   % >= 2 residual df
    mA(j) = mean(y(~b));  mB(j) = mean(y(b));
    sA(j) = std(y(~b));  sB(j) = std(y(b));
    if var(y) == 0, continue; end                 % constant: nothing to test
    if ~isempty(vg) && any(accumarray(vg(ok), 1) == 1), continue; end   % a variance group of one subject
    if ~flip, ord = restrict_permutations(P, ok); end
    if isempty(Z) && ~isempty(vg)                 % blocks: G with the variance groups, as PALM -vg
        X1 = [ones(numel(y), 1), double(b)];
        c = [0; 1];
        [t_obs(j), dif(j), dfw(j)] = welch_G(y, X1, c, vg(ok));
        if flip
            m = mean(y);
            Ystar = m + (y - m) .* F(ok, :);
        else
            Ystar = y(ord);
        end
        [Tj, ~, dfj] = welch_G(Ystar, X1, c, vg(ok));
    elseif isempty(Z)
        dif(j) = mB(j) - mA(j);
        [t_obs(j), dfw(j)] = welch_t(y, b);
        if flip                                   % the residuals of the mean, times the signs (PALM -ise)
            m = mean(y);
            [Tj, dfj] = welch_t(m + (y - m) .* F(ok, :), b);
        else
            [Tj, dfj] = welch_t(y(ord), b);
        end
    else
        Zj = Z(ok, :);
        X0 = [ones(numel(y), 1), Zj];
        X1 = [ones(numel(y), 1), double(b), Zj];
        if rank(X1) < size(X1, 2), continue; end  % a covariate constant or collinear in these subjects
        c = [0; 1; zeros(size(Zj, 2), 1)];
        res = y - X1 * (X1 \ y);
        if sum(res .^ 2) <= 1e-12 * sum((y - mean(y)) .^ 2)   % a perfect fit (e.g. y among its own covariates):
            continue;                             % residuals of rounding size, G meaningless
        end
        v = b;
        if ~isempty(vg), v = vg(ok); end          % blocks: the variance groups
        [t_obs(j), dif(j), dfw(j)] = welch_G(y, X1, c, v);
        fit0 = X0 * (X0 \ y);
        r0 = y - fit0;
        if flip
            Ystar = fit0 + r0 .* F(ok, :);       % Freedman-Lane with sign flips (PALM -ise)
        else
            Ystar = fit0 + r0(ord);              % Freedman-Lane
        end
        [Tj, ~, dfj] = welch_G(Ystar, X1, c, v);
    end
    Zp(:, j) = t_to_z(Tj(:), dfj(:));            % each permutation on its own degrees of freedom (PALM)
    [gu(j), gulo(j), guhi(j)] = hedges_g_boot(y(~b), y(b), opts.n_boot, opts.seed + j);
    if isempty(Z)
        g(j) = gu(j);  glo(j) = gulo(j);  ghi(j) = guhi(j);
    else
        [g(j), glo(j), ghi(j)] = adjusted_g_boot(y, X1, b, opts.n_boot, opts.seed + j);
    end
end
t_obs(~isfinite(t_obs)) = NaN;
dfw(isnan(t_obs)) = NaN;
z_obs = t_to_z(t_obs, dfw);
valid = ~isnan(z_obs);
p_unc = nan(1, K);
for j = find(valid)
    thr = abs(z_obs(j)) * (1 - 1e-10);        % a permutation equal to the data counts despite rounding
    p_unc(j) = (1 + sum(abs(Zp(:, j)) >= thr)) / (opts.n_perm + 1);
end
p_max = stepdown_maxT(abs(z_obs), abs(Zp));   % step-down max-T over the K columns
R = table((1:K)', nA', nB', mA', mB', dif', t_obs', dfw', p_unc', p_max', g', glo', ghi', gu', gulo', guhi', sA', sB', ...
    'VariableNames', {'state', 'nA', 'nB', 'meanA', 'meanB', 'diff', 't', 'df', 'p_unc', 'p_maxT', 'g', ...
                      'g_ci_low', 'g_ci_high', 'g_unadjusted', 'g_unadjusted_ci_low', 'g_unadjusted_ci_high', 'sdA', 'sdB'});
if nargout > 1
    Zp(:, ~valid) = NaN;
    df = inf(1, K);  df(~valid) = NaN;
    D = struct('t_obs', z_obs, 'T', Zp, 'df', df);
end
end

function ord = restrict_permutations(P, ok)
% P: n x nPerm permutations of 1..n; returns the permutations of the
% subjects in OK induced by P: each kept subject goes where P sends it,
% following P further when it lands on a left-out subject (cycle walking)
if all(ok), ord = P; return; end
n = size(P, 1);
keep = find(ok);
local = zeros(n, 1);  local(keep) = 1:numel(keep);
J = P(keep, :);
col = repmat(1:size(P, 2), numel(keep), 1);
bad = ~ok(J);
while any(bad(:))
    J(bad) = P(sub2ind(size(P), J(bad), col(bad)));
    bad = ~ok(J);
end
ord = local(J);
end

function [t, df] = welch_t(Y, b)
% Y: n x P (columns = permutations or one outcome), b: n x 1 logical; t and
% its Welch-Satterthwaite degrees of freedom (P x 1 each)
a = ~b;
ma = mean(Y(a, :), 1);  mb = mean(Y(b, :), 1);
ua = var(Y(a, :), 0, 1) / nnz(a);  ub = var(Y(b, :), 0, 1) / nnz(b);
t = (mb - ma) ./ sqrt(ua + ub);
df = (ua + ub) .^ 2 ./ (ua .^ 2 / (nnz(a) - 1) + ub .^ 2 / (nnz(b) - 1));
t = t(:);  df = df(:);
end

function [g, lo, hi] = hedges_g_boot(a, b, nboot, seed)
% Hedges' g of b - a (hedges_g) and its BCa bootstrap CI (bca_interval):
% subjects resampled within each group; the acceleration from the
% jackknife, each subject of either group left out in turn, within its
% group (strata)
g = hg(a, b);
lo = NaN;  hi = NaN;
if nboot > 0 && isfinite(g)
    rs = RandStream('mrg32k3a', 'Seed', seed);
    gb = zeros(nboot, 1);
    for i = 1:nboot
        gb(i) = hg(a(randi(rs, numel(a), numel(a), 1)), b(randi(rs, numel(b), numel(b), 1)));
    end
    na = numel(a);  nb = numel(b);
    gj = zeros(na + nb, 1);
    for i = 1:na, gj(i) = hg(a([1:i - 1, i + 1:na]), b); end
    for i = 1:nb, gj(na + i) = hg(a, b([1:i - 1, i + 1:nb])); end
    [lo, hi] = bca_interval(g, gb, gj, 0.05, [ones(na, 1); 2 * ones(nb, 1)]);
end
end

function g = hg(a, b)
g = hedges_g(b, a);                           % b - a: the effect of the group isB
end

function [g, lo, hi] = adjusted_g_boot(y, X1, b, nboot, seed)
% the adjusted g (adjusted_g) and its BCa bootstrap CI (bca_interval):
% subjects resampled within each group, in the order of hedges_g_boot (the
% same resamples as the raw g's), the model refitted on each resample and
% on each subject left out (the jackknife of the acceleration, within its
% group)
g = adjusted_g(y, X1, b);
lo = NaN;  hi = NaN;
if nboot > 0 && ~isnan(g)
    rs = RandStream('mrg32k3a', 'Seed', seed);
    ia = find(~b);  ib = find(b);
    gb = nan(nboot, 1);
    for i = 1:nboot
        k = [ia(randi(rs, numel(ia), numel(ia), 1)); ib(randi(rs, numel(ib), numel(ib), 1))];
        gb(i) = adjusted_g(y(k), X1(k, :), b(k));
    end
    if nnz(isfinite(gb)) >= nboot / 2
        n = numel(y);
        gj = nan(n, 1);
        for i = 1:n
            k = [1:i - 1, i + 1:n];
            gj(i) = adjusted_g(y(k), X1(k, :), b(k));
        end
        [lo, hi] = bca_interval(g, gb, gj, 0.05, double(b(:)));
    end
end
end

function g = adjusted_g(y, X1, b)
% the group coefficient (column 2 of X1, the group b) over the pooled
% within-group SD of the raw values, times Hedges' exact J (hedges_g) on
% nA + nB - 2 degrees of freedom; NaN when the model is rank deficient or
% the SD is 0
[Q, Rq] = qr(X1, 0);
d = abs(diag(Rq));
g = NaN;
if any(d <= 1e-10 * max(d)), return; end
beta = Rq \ (Q' * y);
na = nnz(~b);  nb = nnz(b);
df = na + nb - 2;
s = sqrt(((na - 1) * var(y(~b)) + (nb - 1) * var(y(b))) / df);
if s == 0, return; end
J = exp(gammaln(df / 2) - log(sqrt(df / 2)) - gammaln((df - 1) / 2));
g = J * beta(2) / s;
if ~isfinite(g), g = NaN; end
end
