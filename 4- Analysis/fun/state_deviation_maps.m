function [D, grand, coverage] = state_deviation_maps(results)
%STATE_DEVIATION_MAPS Each state's mean connectivity minus the mean of all windows.
%   [D, grand, coverage] = state_deviation_maps(results) from stage 3
%   (CAT_IC_dyn): grand = mean connectivity of all windows (the state means
%   weighted by their numbers of windows), D(:, :, k) = mean_wpli_maps(:, :, k)
%   - grand, coverage(k) = fraction of the windows in state k. The state
%   means share the pattern common to all windows, so their strongest edges
%   look alike; D shows what differs between the states.
M = results.mean_wpli_maps;
K = size(M, 3);
kept = unique(results.labels);                 % the states with members, in the order of the maps
if numel(kept) ~= K
    error('state_deviation_maps:states', '%d states in the labels, %d maps', numel(kept), K);
end
cnt = arrayfun(@(v) nnz(results.labels == v), kept(:)');
coverage = cnt / sum(cnt);
grand = sum(M .* reshape(coverage, 1, 1, K), 3);
D = M - grand;
end
