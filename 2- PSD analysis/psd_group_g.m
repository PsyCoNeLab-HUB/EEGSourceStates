function g = psd_group_g(G, Y)
%PSD_GROUP_G The descriptive effect size of one comparison of psd_groups, per column of Y.
%   g = psd_group_g(G, Y), G one element of psd_groups and Y the values of
%   the level's recordings (recordings x columns): 1 x columns, A - B, no
%   covariates (descriptive):
%   - group comparisons: Hedges' g of the two groups (hedges_g);
%   - paired comparisons: g_av over the subjects with both values, the
%     mean difference over sqrt((sd_A^2 + sd_B^2) / 2) times Hedges' J on
%     n - 1 df, as the tests' g without covariates (perm_paired_maxT); NaN
%     with fewer than 3 pairs (also a column without any pair);
%   - group x change comparisons: Hedges' g of the groups' changes
%     (change{1} - change{2} of each subject), as the tests' g without
%     covariates (perm_ancova_maxT on the changes).
if isvector(Y), Y = Y(:); end
P = size(Y, 2);
g = nan(1, P);
switch G.kind
    case 'paired'
        A = Y(G.pairs(:, 1), :);  B = Y(G.pairs(:, 2), :);
        miss = isnan(A) | isnan(B);
        A(miss) = NaN;  B(miss) = NaN;
        m = sum(~miss, 1);
        s = sqrt((var(A, 0, 1, 'omitnan') + var(B, 0, 1, 'omitnan')) / 2);
        df = m - 1;
        % Hedges' J only where it is defined (df >= 2, 3 pairs or more):
        % gammaln stops on the negative argument of a column with fewer
        % than 2 pairs (e.g. a band missing in every recording)
        J = nan(1, P);
        k = df >= 2;
        J(k) = exp(gammaln(df(k) / 2) - log(sqrt(df(k) / 2)) - gammaln((df(k) - 1) / 2));
        g = J .* mean(A - B, 1, 'omitnan') ./ s;
        g(m < 3 | ~(s > 0)) = NaN;
    case 'change'
        D = Y(G.pairs(:, 1), :) - Y(G.pairs(:, 2), :);
        for j = 1:P, g(j) = hedges_g(D(G.isA, j), D(~G.isA, j)); end
    otherwise
        if size(G.in, 2) ~= 2, return; end
        for j = 1:P, g(j) = hedges_g(Y(G.in(:, 1), j), Y(G.in(:, 2), j)); end
end
g(~isfinite(g)) = NaN;
end
