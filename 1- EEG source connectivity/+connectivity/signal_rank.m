function r = signal_rank(X, noise)
%SIGNAL_RANK Independent signals in the rows of X, the rounding of 32-bit floats or of integers not counted.
%   r = connectivity.signal_rank(X), X nSignals x nSamples (real)
%   r = connectivity.signal_rank(X, noise): nor a rounding noise of
%   variance noise in each signal (that of files of integers:
%   get_eeg_data, eeg.info.quantisation_noise; 0 = none)
%   The singular values of the centred signals above n * eps('single')
%   times the largest, n the number of signals: the tolerance of
%   MNE-Python's estimate_rank with tol = 'float32' (mne/rank.py,
%   _estimate_rank_from_s: tol = s.shape[-1] * max_s * eps with eps =
%   np.finfo(np.float32).eps; rank = sum(s > tol)), the one MNE uses for
%   data saved as 32-bit floats, as EEGLAB saves them. Computed from the
%   eigenvalues e of the covariance (e proportional to s^2):
%   e > (n * eps('single'))^2 * max(e), 5.1e-11 of the largest for 60
%   signals, 2.4e-10 for 129. Signals of real recordings, at least the
%   amplifier's noise, lie far above it; the rounding of 32-bit floats far
%   below.
%   Files of integers (16-bit EDF, BDF, BrainVision INT_16) round each
%   value to a step q: a noise of variance q^2 / 12 in every signal, far
%   above that limit, which fills the dimensions that cleaning removed
%   (ICA, interpolation) when cleaned data are saved in such a file. With
%   noise, eigenvalues up to 2 * noise are not counted either (the
%   eigenvalues of the rounding noise alone, also after the average
%   reference or another linear map that does not amplify it, are at most
%   noise): the larger of the two limits. Dimensions of the data below
%   the rounding noise are not counted: the file does not keep them.
%   Used by run_pipeline (data_rank, the channels; the data rank is also
%   LCMV's kappa with S.lcmv_kappa = 'rank', get_inverse_solution, and
%   bounds the rank of the regions) and connectivity.
%   symmetric_orthogonalisation (the regions). A fixed limit
%   of 1e-12 of the largest eigenvalue (singular values 1e-6 of the
%   largest) could count the rounding of recordings saved as 32-bit floats
%   after cleaning as one more signal (tests/test_static_estimators.m,
%   test_signal_rank_rule).
if nargin < 2 || isempty(noise) || ~isfinite(noise), noise = 0; end
X = double(X);
n = size(X, 1);
Xc = X - mean(X, 2);
e = eig(Xc * Xc' / max(1, size(Xc, 2)), 'vector');
r = nnz(e > max((n * double(eps('single'))) ^ 2 * max(e), 2 * noise));
end
