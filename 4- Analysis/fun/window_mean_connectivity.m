function [m, first, seg] = window_mean_connectivity(X, fs, band_hz, segments, onset_s, S)
%WINDOW_MEAN_CONNECTIVITY Mean connectivity of every window of one recording's region signals.
%   [m, first, seg] = window_mean_connectivity(X, fs, band_hz, segments, onset_s, S)
%   X        regions x samples, broadband (as stage 1 saves them, S.save_scouts)
%   band_hz  the recording's band edges (info.band_hz of its stage 1 output)
%   As stage 1: band-pass piece by piece (bandpass_pieces), windows of the
%   measure clustered, S.state_conn (get_all_connectivity_mats). m = each
%   window's mean over the edges (lower triangle), first = the windows'
%   first samples, seg = the band-passed pieces (stage 1's info.segments).
So = S;
So.conn = {S.conn{S.co}};
[y, seg] = bandpass_pieces(X, fs, band_hz(1), band_hz(2), segments, onset_s, S);
[cm, ~, ~, info] = get_all_connectivity_mats(y, fs, band_hz(1), band_hz(2), seg, So);
m = edge_mean(cm{1});
first = info.windows{1}.first_sample(:);
end

function m = edge_mean(A)
% windows x regions x regions -> windows x 1
n = size(A, 2);
A = reshape(double(A), size(A, 1), n * n);
m = mean(A(:, tril(true(n), -1)), 2);
end
