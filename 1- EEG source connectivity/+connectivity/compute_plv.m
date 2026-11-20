function plv = compute_plv(phase)
%COMPUTE_PLV Phase-locking value of every pair of signals (Lachaux et al. 1999).
%   plv = compute_plv(phase), phase signals x samples (radians: the angle of
%   the analytic signal): plv(i, j) = |mean over t of exp(1i (phase(i, t) -
%   phase(j, t)))|, signals x signals, symmetric, 0 on the diagonal. The
%   definition that the tests compare plv_wpli_sliding_window with.
E = exp(1i * double(phase));
plv = abs(E * E') / size(phase, 2);
plv(1:size(plv, 1) + 1:end) = 0;
end
