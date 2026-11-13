function f = cvi_index(name, labels, X, K, fun)
%CVI_INDEX A cluster validity index of the CVIK toolbox, with either version of its functions.
%   f = cvi_index(name, labels, X, K): name 'ch', 'db2', 'pbm', 'sdbw', 'sf',
%   'sv', 'xb' or 'wb' (the function <name>index of CVIK), labels the
%   cluster of each row of X (1..K), K the number of clusters.
%   An edited version of CVIK has functions that take K as a third
%   argument and score a solution with an empty cluster (a label of 1..K
%   without members) or a single cluster as the worst possible, -Inf for
%   the indices to maximise (ch, pbm, sf, sv) and +Inf for those to
%   minimise (db2, sdbw, xb, wb). The published CVIK
%   (github.com/adanjoga/cvik-toolbox, commit 22382ec) takes (labels, X)
%   only and gives the same values when every cluster has members
%   (identical on test data), NaN or an error otherwise. This function
%   calls the version on the path and gives the edited version's value in
%   these cases, so both versions give the same results.
%   f = cvi_index(..., fun): the index function to call (tests).
if nargin < 5, fun = str2func([name 'index']); end
if nargin(fun) == -4 || nargin(fun) == 3          % edited version: (labels, X, K, ...)
    f = fun(labels, X, K);
    return
end
if K == 1 || ~all(ismember(1:K, labels))          % published CVIK: the edited version's rule
    if ismember(name, {'ch', 'pbm', 'sf', 'sv'}), f = -Inf; else, f = Inf; end
    return
end
f = fun(labels, X);
end
