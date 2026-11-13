function Y = phase_randomise(X, rs)
%PHASE_RANDOMISE Multivariate phase-randomised surrogate (Prichard & Theiler 1994).
%   Y = phase_randomise(X, rs) adds the same random phase, drawn from the
%   RandStream rs, to every row of X at each frequency. Every row keeps its
%   amplitude spectrum and every pair of rows its cross-spectrum (so
%   coherence, lagged phase coupling and static wPLI are kept), while any
%   change of the coupling over time is destroyed. X is nRows x nSamples.
%   The same as ROInets' generate_phase_surrogates(X', true) (OHBA
%   MEG-ROI-nets, Colclough et al. 2015, NeuroImage 117:439; as used in
%   var-EEG-FC, Allouch et al. 2023): the
%   same phase for every row, the DC and the Nyquist term kept; ROInets
%   then rescales to the original mean and SD, which the phase shift
%   already keeps. With the same random numbers the two give the same
%   values (tests/test_reference_states.m).
[c, n] = size(X);
F = fft(X, [], 2);
h = floor((n - 1) / 2);
phi = 2 * pi * rand(rs, 1, h);
rot = ones(1, n);
rot(2:h + 1) = exp(1i * phi);
rot(n - h + 1:n) = exp(-1i * fliplr(phi));
Y = reshape(real(ifft(F .* rot, [], 2)), c, n);
end
