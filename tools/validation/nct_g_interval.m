function [lo, hi] = nct_g_interval(g, na, nb, alpha)
%NCT_G_INTERVAL Confidence interval of Hedges' g from the noncentral t distribution.
%   [lo, hi] = nct_g_interval(g, na, nb) gives the 95% interval of the
%   standardised difference of two groups of na and nb subjects from its
%   Hedges' g (hedges_g); nct_g_interval(..., alpha) the 100(1 - alpha)%
%   interval. The pivot of Steiger and Fouladi (1997) and Hedges and Olkin
%   (1985): Cohen's d = g / J, t = d sqrt(na nb / (na + nb)) follows a
%   noncentral t on na + nb - 2 degrees of freedom whose noncentrality is
%   delta sqrt(na nb / (na + nb)); the noncentralities that put t at
%   the 1 - alpha/2 and alpha/2 quantiles (nctcdf, fzero) are the limits,
%   divided by sqrt(na nb / (na + nb)) and multiplied by Hedges' exact J
%   (hedges_g), as for g itself. Exact for normal values with equal
%   variances in the two groups. NaN when g is not finite or a group has
%   fewer than 2 subjects. Not used by the pipeline (perm_ancova_maxT gives
%   the BCa bootstrap interval, bca_interval, which also holds with
%   covariates and unequal variances): the reference of g_interval_coverage.
if nargin < 4, alpha = 0.05; end
lo = NaN;  hi = NaN;
df = na + nb - 2;
if ~isfinite(g) || na < 2 || nb < 2, return; end
J = exp(gammaln(df / 2) - log(sqrt(df / 2)) - gammaln((df - 1) / 2));
s = sqrt(na * nb / (na + nb));
t = g / J * s;
lam = [ncp_at(t, df, 1 - alpha / 2), ncp_at(t, df, alpha / 2)];
lo = J * lam(1) / s;  hi = J * lam(2) / s;
end

function lam = ncp_at(t, df, p)
% the noncentrality at which nctcdf(t, df, lam) = p (decreasing in lam)
f = @(l) nctcdf(t, df, l) - p;
w = 5;
a = t - w;  b = t + w;
while f(a) < 0, a = a - w; end
while f(b) > 0, b = b + w; end
lam = fzero(f, [a, b]);
end
