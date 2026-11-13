function [C, n_win] = subject_state_contrasts(X, labels, K, min_windows)
%SUBJECT_STATE_CONTRASTS One recording's connectivity in each state minus its mean over all windows.
%   [C, n_win] = subject_state_contrasts(X, labels, K, min_windows) with X
%   the recording's windows (windows x edges) and labels their states
%   (1..K): C(:, k) = mean of the windows in state k - mean of all windows
%   (edges x K, single), NaN for a state with fewer than MIN_WINDOWS
%   windows; n_win(k) = windows in state k. Taking each recording's own mean
%   off keeps what is specific to the state, without the differences
%   between recordings in overall connectivity (cap, alpha power), and
%   gives one value per recording, so the recordings, not the windows,
%   are the units of the tests (network_block_tests).
n_win = accumarray(labels(:), 1, [K 1])';
C = nan(size(X, 2), K, 'single');
m_all = mean(X, 1);
for k = find(n_win >= max(1, min_windows))
    C(:, k) = mean(X(labels == k, :), 1) - m_all;
end
end
