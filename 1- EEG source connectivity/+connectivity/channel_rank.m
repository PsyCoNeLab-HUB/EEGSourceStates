function r = channel_rank(X, noise)
%CHANNEL_RANK Data rank of EEG channels after the average reference, the rounding of each channel's values not counted.
%   r = connectivity.channel_rank(X, noise)
%   X      nChannels x nSamples, the channels used (any reference)
%   noise  the variance of each channel's rounding noise (nChannels x 1:
%          get_eeg_data, eeg.rounding_noise of these rows; or one value for
%          all; 0 = none)
%   The independent signals of the average-referenced channels
%   (connectivity.signal_rank). One step for every channel (or none): the
%   rule of a single noise variance, unchanged. Channels of different
%   steps (an auxiliary channel of a wider range labelled as EEG among
%   16-bit EEG channels): the noise covariance of the referenced channels,
%   P diag(noise) P with P the average reference, so that each channel's
%   rounding is measured against its own step rather than the largest; a
%   channel without a step among channels with one is given the smallest
%   step's noise (a floor that keeps the whitening well conditioned; its
%   signal far above it is counted).
%   Used by run_pipeline (data_rank, the qc column, LCMV's kappa 'rank')
%   and the PSD analysis (psd_spectra, LCMV's kappa 'rank'), so that both
%   count the same.
X = double(X);
n = size(X, 1);
Y = X - mean(X, 1);                            % average reference
if nargin < 2 || isempty(noise), noise = 0; end
noise = double(noise(:));
noise(~isfinite(noise)) = 0;
if isscalar(noise) || all(noise == noise(1))
    r = connectivity.signal_rank(Y, noise(1));
    return
end
if numel(noise) ~= n
    error('channel_rank:noise', '%d noise variances for %d channels', numel(noise), n);
end
none = noise <= 0;
noise(none) = min(noise(~none));
P = eye(n) - ones(n) / n;
r = connectivity.signal_rank(Y, P * diag(noise) * P);
end
