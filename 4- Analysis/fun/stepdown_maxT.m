function p = stepdown_maxT(z, Z)
%STEPDOWN_MAXT Step-down max-T family-wise p-values from the permutations of every test.
%   p = stepdown_maxT(z, Z)
%   z   1 x K: |statistic| of each test in the data (z values), NaN = not
%       tested (its p is NaN and it takes no part)
%   Z   B x K: |statistic| of each test in each of the B permutations (or
%       sign flips), the same draws for every test; NaN in a draw counts as
%       below every value (as max ignores it)
%   p   1 x K: Westfall & Young's (1993) step-down max-T adjusted p
%       (Ge, Dudoit & Speed 2003, Test 12:1, the step-down maxT
%       procedure). The tests are ordered by
%       |z|, largest first: r_1, ..., r_m. In each draw b, u_j(b) is the
%       largest |statistic| over the tests r_j, ..., r_m (those not more
%       significant than r_j); p~_j = (1 + #{b: u_j(b) >= |z_rj|}) / (B + 1)
%       (the data counted as one draw, as the single-step p of this
%       pipeline), and p(r_j) = max(p~_1, ..., p~_j), so that the order of
%       the p follows that of the |z|.
%   The first step is the single-step max-T test over all the tests: the
%   smallest p is unchanged; each later test is compared with the maximum
%   over the tests not yet rejected only, so its p is equal or smaller
%   than the single-step p, with the same strong control of the family-wise
%   error (under subset pivotality, as the single-step test). It equals the
%   closed testing (Marcus, Peritz & Gabriel 1976) of the max-T tests of
%   every subset of the tests (test_reference_statistics). A draw equal to
%   the data counts, despite rounding (relative tolerance 1e-10).
z = z(:)';
K = numel(z);
p = nan(1, K);
valid = find(~isnan(z));
if isempty(valid), return; end
B = size(Z, 1);
if size(Z, 2) ~= K, error('stepdown_maxT:size', 'Z must have one column per test (%d), not %d', K, size(Z, 2)); end
[zs, o] = sort(abs(z(valid)), 'descend');
N = abs(Z(:, valid(o)));
N(isnan(N)) = -Inf;
U = cummax(N, 2, 'reverse');                         % u_j(b): the largest over tests j..m
pt = (1 + sum(U >= zs * (1 - 1e-10), 1)) / (B + 1);
p(valid(o)) = cummax(pt);
end
