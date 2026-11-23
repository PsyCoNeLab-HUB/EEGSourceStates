function [lo, hi] = bca_interval(stat, bstat, jstat, alpha, strata)
%BCA_INTERVAL Bias-corrected and accelerated (BCa) bootstrap confidence interval.
%   [lo, hi] = bca_interval(stat, bstat, jstat) gives the 95% BCa interval
%   of a statistic from its value stat, its bootstrap values bstat (one
%   per resample) and its jackknife values jstat (one per left-out
%   observation); bca_interval(..., alpha) the 100(1 - alpha)% interval.
%   bca_interval(..., alpha, strata): the observations were resampled
%   within groups (strata: the group of each jackknife value), e.g. the
%   subjects of each group for the difference of two groups.
%   The steps and formulas of MATLAB's bootci with 'Type', 'bca' (its
%   function bootbca, after DiCiccio and Efron 1996; Efron 1987), so that
%   both give the same interval from the same resamples:
%   - bias correction z0 = norminv(share of bstat below stat + half the
%     share equal to it);
%   - acceleration a = sum(l.^3) / (6 sum(l.^2)^1.5), l the influence
%     values of the observations from the jackknife: mean(jstat) - jstat
%     (bootci's), 0 when all are 0;
%   - the percentiles normcdf(z0 + (z0 + z) / (1 - a (z0 + z))) of bstat
%     (prctile), z = norminv(alpha/2) and -norminv(alpha/2); with z0 = Inf
%     or -Inf, the largest or the smallest value.
%   With strata, a is the skewness / 6 of the statistic's linear
%   approximation over groups resampled separately (Davison and Hinkley
%   1997, sections 3.2 and 5.3): each value's influence l = (n_g - 1) /
%   n_g (mean of its group's jstat - jstat), n_g its group's size, the
%   jackknife estimate of its empirical influence over n_g; with one
%   group the same a as without strata.
%   Non-finite bootstrap or jackknife values are left out first; NaN when
%   none is left.
if nargin < 4 || isempty(alpha), alpha = 0.05; end
if nargin < 5 || isempty(strata), strata = ones(size(jstat)); end
bstat = bstat(isfinite(bstat));
ok = isfinite(jstat(:));
strata = strata(:);  strata = strata(ok);
jstat = jstat(:);  jstat = jstat(ok);
lo = NaN;  hi = NaN;
if isempty(bstat) || isempty(jstat) || ~isfinite(stat), return; end
z0 = norminv(mean(bstat < stat) + mean(bstat == stat) / 2);
s = zeros(size(jstat));
[~, ~, g] = unique(strata);
for k = 1:max(g)
    in = g == k;
    ng = nnz(in);
    s(in) = (mean(jstat(in)) - jstat(in)) * (ng - 1) / max(ng, 1);
end
if all(s == 0)
    a = 0;
else
    a = sum(s .^ 3) / sum(s .^ 2) ^ 1.5 / 6;
end
z = norminv(alpha / 2) * [1, -1];
p = 100 * normcdf(z0 + (z0 + z) ./ (1 - a * (z0 + z)));
if z0 == Inf, p(:) = 100; end
if z0 == -Inf, p(:) = 0; end
q = sort(prctile(bstat(:), p));
lo = q(1);  hi = q(2);
end
