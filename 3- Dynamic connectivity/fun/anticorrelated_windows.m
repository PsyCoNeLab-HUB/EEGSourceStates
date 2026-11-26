function [overall, by_state] = anticorrelated_windows(maps, X, L)
%ANTICORRELATED_WINDOWS Share of the windows anti-correlated with the map of their state.
%   [overall, by_state] = anticorrelated_windows(maps, X, L)
%   maps      edges x K state maps, each turned to correlate positively with
%             its own windows (a clustering that ignores polarity gives maps
%             of arbitrary sign)
%   X         edges x windows; L: 1 x windows, the state of each (1..K)
%   overall   the share of all windows whose product with their state's map
%             is negative: windows that a clustering ignoring polarity put
%             in the state of their opposite pattern
%   by_state  1 x K, the share within each state (NaN for a state without
%             windows): a state can mix opposite patterns while the overall
%             share stays small
K = size(maps, 2);
L = L(:)';
fit = maps' * X;                                     % K x windows
fit = fit(L + K * (0:numel(L) - 1));                 % each window's product with its own state's map
overall = mean(fit < 0);
by_state = nan(1, K);
for i = 1:K
    in = L == i;
    if any(in), by_state(i) = mean(fit(in) < 0); end
end
end
