function [R, D] = perm_paired_maxT(Y1, Y0, Z, opts)
%PERM_PAIRED_MAXT Paired (within-subject) sign-flip test per column, max-statistic across columns.
%   R = perm_paired_maxT(Y1, Y0, Z, opts)
%   [R, D] = perm_paired_maxT(...) also returns the sign-flip statistics,
%   in the shapes of perm_ancova_maxT (for the family test and
%   cluster_perm_test): D.t_obs (1 x K) and D.T (draws x K, the same signs
%   in every column) as z values, D.df (1 x K) Inf (NaN when not tested)
%   Y1, Y0  n x K: the two recordings of each of n subjects (row i of Y1 and
%           of Y0 are the same subject), one column per state, channel or
%           feature; NaN = missing (the pair is left out of that column).
%           Effects are Y1 - Y0
%   Z       n x q covariates of the pairs ([] for none): a covariate with the
%           same value in both recordings (age) as that value, one that
%           changes (vigilance, data kept) as its difference (unit_covariates)
%   opts    .n_perm, .seed, .n_boot (bootstrap resamples of the effect
%           sizes; 0 = no CI), .centre (1 x q logical, all true by
%           default): the covariates centred on each column's pairs, so
%           that b0 is the mean change at their mean (a covariate equal in
%           both recordings); a difference not centred (false) leaves b0 the
%           change at no change of that covariate: the part of the change
%           that the covariate's change explains is removed
%
%   The test. Without covariates: the one-sample t of the differences
%   d = Y1 - Y0, t = mean(d) / (sd(d) / sqrt(n)), df = n - 1; its null from
%   random sign flips of the differences, one sign per subject and draw,
%   the same draw for every column (FieldTrip's depsamplesT statistic with
%   the conditions swapped within units; PERMUTOOLS' permuttest; PALM's
%   one-sample test with -ise; NBS's GLM.exchange with one block per
%   subject). It is exact when the two recordings of a subject are
%   exchangeable under the null (same distribution, e.g. no order effect
%   in their spread). When 2^n - 1 <= opts.n_perm every sign pattern but
%   the data's is drawn once (exhaustive, as PALM does): p is then the
%   exact share of the 2^n patterns, the data's included; otherwise
%   opts.n_perm random patterns, p = (1 + #) / (n_perm + 1).
%   With covariates: d = b0 + Z c + e, the intercept b0 (the change at the
%   centred covariates' mean and at no change of the others, opts.centre)
%   tested by its t on n - 1 - q df; Freedman-Lane with sign flips (PALM's
%   -ise with an intercept contrast and the covariates as nuisance; Winkler
%   et al. 2014, NeuroImage 92:381, Table 2): the residuals of d ~ Z (no
%   intercept) are flipped, added back to its fit and the full model
%   refitted. Approximate: it assumes independent and symmetric errors.
%   Every t is converted to z on its df (t_to_z) before the p-values are
%   counted, as perm_ancova_maxT does. A column with fewer than q + 3 pairs,
%   no variance or a perfect fit gives NaN, never a p-value.
%
%   Effect sizes: g = g_av, the mean difference (the adjusted b0 with
%   covariates) over the root mean square of the two conditions' SDs,
%   sqrt((sd1^2 + sd0^2) / 2), times Hedges' exact J on n - 1 df:
%   PERMUTOOLS' booteffectsize(Y1, Y0, 'paired', 1, 'effect', 'cohen',
%   'correct', 1) (Crosse et al. 2024); on the scale of the between-group g
%   (Lakens 2013, d_av, there over the mean of the two SDs). Its 95% CI:
%   BCa (bca_interval) over n_boot resamples of the pairs, the acceleration
%   from the jackknife over the pairs (as MATLAB's bootci with the pairs as
%   rows). d_z, the mean difference over the SD of the differences, is the
%   standardised effect of the test itself (no correction, no CI).
%   g_unadjusted (and CI): g_av of the raw values, equal to g without
%   covariates.
%
%   R (table, one row per column), with the variable names of
%   perm_ancova_maxT (its 'B' is the side whose effect is reported, here
%   Y1): state, nA, nB (both the number of pairs), meanA, meanB (of Y0 and
%   Y1 on the column's pairs), diff (mean of Y1 - Y0, or b0), t, df, p_unc,
%   p_maxT (FWER over the K columns: the largest |z| of each draw), g,
%   g_ci_low, g_ci_high, g_unadjusted, g_unadjusted_ci_low,
%   g_unadjusted_ci_high, sdA, sdB, d_z.
[n, K] = size(Y1);
if ~isequal(size(Y0), [n, K]), error('perm_paired_maxT:size', 'Y1 and Y0 must have the same size'); end
if nargin < 3, Z = []; end
q = size(Z, 2);
centre = true(1, q);
if isfield(opts, 'centre') && ~isempty(opts.centre), centre = logical(opts.centre(:)'); end
F = paired_sign_draws(n, opts.n_perm, opts.seed);
t_obs = nan(1, K);  dfw = nan(1, K);  Zp = nan(size(F, 2), K);
nn = zeros(1, K);  m1 = nan(1, K);  m0 = m1;  s1 = m1;  s0 = m1;  dif = m1;  g = m1;  glo = m1;  ghi = m1;
gu = m1;  gulo = m1;  guhi = m1;  dz = m1;
for j = 1:K
    ok = ~isnan(Y1(:, j)) & ~isnan(Y0(:, j));
    if q > 0, ok = ok & all(~isnan(Z), 2); end
    a = Y1(ok, j);  b = Y0(ok, j);  d = a - b;
    m = numel(d);  nn(j) = m;
    if m < q + 3, continue; end                   % >= 2 residual df
    m1(j) = mean(a);  m0(j) = mean(b);  s1(j) = std(a);  s0(j) = std(b);
    if var(d) == 0, continue; end                 % the same change in every pair (or none): nothing to test
    dz(j) = mean(d) / std(d);
    if q == 0
        dif(j) = mean(d);
        [t_obs(j), dfw(j)] = one_sample_t(d);
        [Tj, dfj] = one_sample_t(d .* F(ok, :));
    else
        Zj = Z(ok, :);
        Zj(:, centre) = Zj(:, centre) - mean(Zj(:, centre), 1);   % b0 at their mean (and no change of the others)
        X1 = [ones(m, 1), Zj];
        if rank(X1) < size(X1, 2), continue; end  % a covariate constant or collinear in these pairs
        res = d - X1 * (X1 \ d);
        if sum(res .^ 2) <= 1e-12 * sum((d - mean(d)) .^ 2), continue; end   % a perfect fit
        [t_obs(j), dif(j), dfw(j)] = intercept_t(d, X1);
        fit0 = Zj * (Zj \ d);                      % the model without the intercept (Freedman-Lane)
        [Tj, ~, dfj] = intercept_t(fit0 + (d - fit0) .* F(ok, :), X1);
    end
    Zp(:, j) = t_to_z(Tj(:), repmat(dfj, numel(Tj), 1));
    [gu(j), gulo(j), guhi(j)] = g_av_boot(a, b, [], opts.n_boot, opts.seed + j);
    if q == 0
        g(j) = gu(j);  glo(j) = gulo(j);  ghi(j) = guhi(j);
    else
        [g(j), glo(j), ghi(j)] = g_av_boot(a, b, X1, opts.n_boot, opts.seed + j);
    end
end
t_obs(~isfinite(t_obs)) = NaN;
dfw(isnan(t_obs)) = NaN;
z_obs = t_to_z(t_obs, dfw);
valid = ~isnan(z_obs);
N = size(F, 2);
p_unc = nan(1, K);  p_max = nan(1, K);
maxZ = max(abs(Zp(:, valid)), [], 2);
for j = find(valid)
    thr = abs(z_obs(j)) * (1 - 1e-10);            % a draw equal to the data counts despite rounding
    p_unc(j) = (1 + sum(abs(Zp(:, j)) >= thr)) / (N + 1);
    p_max(j) = (1 + sum(maxZ >= thr)) / (N + 1);
end
R = table((1:K)', nn', nn', m0', m1', dif', t_obs', dfw', p_unc', p_max', g', glo', ghi', gu', gulo', guhi', ...
    s0', s1', dz', 'VariableNames', {'state', 'nA', 'nB', 'meanA', 'meanB', 'diff', 't', 'df', 'p_unc', 'p_maxT', ...
    'g', 'g_ci_low', 'g_ci_high', 'g_unadjusted', 'g_unadjusted_ci_low', 'g_unadjusted_ci_high', 'sdA', 'sdB', 'd_z'});
if nargout > 1
    Zp(:, ~valid) = NaN;
    df = inf(1, K);  df(~valid) = NaN;
    D = struct('t_obs', z_obs, 'T', Zp, 'df', df);
end
end

function [t, df] = one_sample_t(D)
% the one-sample t of every column of D (pairs x draws) and its df
m = size(D, 1);
t = mean(D, 1) ./ (std(D, 0, 1) / sqrt(m));
df = m - 1;
t = t(:);
end

function [t, b0, df] = intercept_t(D, X1)
% the t of the intercept of D ~ X1 (every column of D), on n - p df
[Q, Rq] = qr(X1, 0);
B = Rq \ (Q' * D);
res = D - X1 * B;
df = size(X1, 1) - size(X1, 2);
Ri = Rq \ eye(size(Rq));
v11 = sum(Ri(1, :) .^ 2);                         % (X1'X1)^-1 (1, 1)
se = sqrt(sum(res .^ 2, 1) / df * v11);
b0 = B(1, :);
t = (b0 ./ se)';
end

function [g, lo, hi] = g_av_boot(a, b, X1, nboot, seed)
% g_av of a - b (the adjusted b0 with X1 = [1, Z]) and its BCa bootstrap CI
% (bca_interval): the pairs resampled; the acceleration from the jackknife
% over the pairs
g = g_av(a, b, X1);
lo = NaN;  hi = NaN;
if nboot > 0 && isfinite(g)
    rs = RandStream('mrg32k3a', 'Seed', seed);
    m = numel(a);
    gb = nan(nboot, 1);
    for i = 1:nboot
        k = randi(rs, m, m, 1);
        gb(i) = g_av(a(k), b(k), rows(X1, k));
    end
    if nnz(isfinite(gb)) >= nboot / 2
        gj = nan(m, 1);
        for i = 1:m
            k = [1:i - 1, i + 1:m];
            gj(i) = g_av(a(k), b(k), rows(X1, k));
        end
        [lo, hi] = bca_interval(g, gb(isfinite(gb)), gj, 0.05);
    end
end
end

function X = rows(X, k)
if ~isempty(X), X = X(k, :); end
end

function g = g_av(a, b, X1)
% (mean(a - b), or the intercept of a - b ~ X1) over sqrt((var(a) +
% var(b)) / 2), times Hedges' exact J on n - 1 df (booteffectsize: paired,
% cohen, correct); NaN when the SD is 0 or the model rank deficient
m = numel(a);
s = sqrt((var(a) + var(b)) / 2);
g = NaN;
if m < 3 || s == 0, return; end
if isempty(X1)
    mu = mean(a - b);
else
    [Q, Rq] = qr(X1, 0);
    dr = abs(diag(Rq));
    if any(dr <= 1e-10 * max(dr)), return; end
    beta = Rq \ (Q' * (a - b));
    mu = beta(1);
end
df = m - 1;
J = exp(gammaln(df / 2) - log(sqrt(df / 2)) - gammaln((df - 1) / 2));
g = J * mu / s;
if ~isfinite(g), g = NaN; end
end
