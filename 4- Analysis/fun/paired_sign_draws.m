function F = paired_sign_draws(n, n_perm, seed)
%PAIRED_SIGN_DRAWS Sign flips of n paired differences: every pattern, or random ones.
%   F = paired_sign_draws(n, n_perm, seed): n x draws signs (+1, -1), the
%   same for every feature or edge of a test. When 2^n - 1 <= n_perm, every
%   sign pattern but the identity (the data), once each (exhaustive, as
%   PALM does when the permutations asked for reach their number): a p of
%   (1 + #draws at least as extreme) / (draws + 1) is then the exact share
%   of the 2^n patterns. Otherwise n_perm random patterns, one sign per
%   subject and draw (stream mrg32k3a of the seed). Used by
%   perm_paired_maxT and compute_NBS_analysis.
if n < 31 && 2 ^ n - 1 <= n_perm
    k = 1:(2 ^ n - 1);
    F = 1 - 2 * double(bitget(repmat(k, n, 1), repmat((1:n)', 1, numel(k))));
else
    rs = RandStream('mrg32k3a', 'Seed', seed);
    F = 2 * (rand(rs, n, n_perm) > 0.5) - 1;
end
end
