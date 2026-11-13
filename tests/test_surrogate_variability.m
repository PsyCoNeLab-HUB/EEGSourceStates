function tests = test_surrogate_variability
%TEST_SURROGATE_VARIABILITY Tests of the surrogate comparison of window-to-window variability (stage 4).
%   From the pipeline folder:  results = runtests('tests/test_surrogate_variability.m')
%   Synthetic region signals: window_mean_connectivity on a recording and on
%   its multivariate phase-randomised surrogate (phase_randomise), as
%   surrogate_variability computes them; the family itself runs in
%   test_integration.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.S = setup_toolboxes(dev_settings());
end

function test_changing_coupling_is_more_variable_than_its_surrogates(tc)
% 6 regions sharing an 8-12 Hz rhythm with lags, each region's power
% constant: coupling switched on and off in 5 s blocks, or the same
% coupling throughout. The SD of the windows' mean wPLI is well above the
% stationary surrogates' for the first, about theirs for the second, and
% the surrogate keeps the mean level and stage 1's windows.
S = tc.TestData.S;
fs = 128;  n = 240 * fs;  t = (0:n - 1) / fs;
rs = RandStream('mt19937ar', 'Seed', 5);
on = mod(floor(t / 5), 2) == 0;                          % 5 s on, 5 s off
for kind = ["changing", "stationary"]
    if kind == "changing", c = 0.95 * on; else, c = 0.95 * sqrt(0.5) * ones(1, n); end
    s = alpha_noise(rs, 1, n, fs);
    X = zeros(6, n);
    for r = 1:6                                          % lags of 0-5 samples (0-39 ms)
        X(r, :) = c .* circshift(s, r - 1) + sqrt(1 - c .^ 2) .* alpha_noise(rs, 1, n, fs) + 0.1 * randn(rs, 1, n);
    end
    [m, first, seg] = window_mean_connectivity(X, fs, [8 12], [1 n], 0, S);
    [ms, first_s, seg_s] = window_mean_connectivity(phase_randomise(X, RandStream('mrg32k3a', 'Seed', 1)), ...
        fs, [8 12], [1 n], 0, S);
    verifyEqual(tc, first_s, first);                     % the same windows
    verifyEqual(tc, seg_s, seg);
    ratio = std(m) / std(ms);
    if kind == "changing"
        verifyGreaterThan(tc, ratio, 1.5);
    else
        verifyGreaterThan(tc, ratio, 0.8);
        verifyLessThan(tc, ratio, 1.25);
        verifyEqual(tc, mean(ms), mean(m), 'AbsTol', 0.03);   % static coupling kept
    end
end
end

function test_surrogate_ratio_is_one_on_average_for_stationary_noise(tc)
% no coupling at all: real and surrogate are the same process, so over
% several recordings the ratio's median is 1
S = tc.TestData.S;
fs = 128;  n = 120 * fs;
rs = RandStream('mt19937ar', 'Seed', 6);
ratio = zeros(1, 6);
for k = 1:6
    X = alpha_noise(rs, 5, n, fs) + 0.1 * randn(rs, 5, n);
    m = window_mean_connectivity(X, fs, [8 12], [1 n], 0, S);
    ms = window_mean_connectivity(phase_randomise(X, RandStream('mrg32k3a', 'Seed', k)), fs, [8 12], [1 n], 0, S);
    ratio(k) = std(m) / std(ms);
end
verifyLessThan(tc, abs(median(ratio) - 1), 0.12);
end

function x = alpha_noise(rs, k, n, fs)
% k rows of Gaussian noise with a flat 8-12 Hz spectrum, unit variance
f = (0:n - 1) * fs / n;
in = (f >= 8 & f <= 12) | (f >= fs - 12 & f <= fs - 8);
F = fft(randn(rs, k, n), [], 2);
F(:, ~in) = 0;
x = real(ifft(F, [], 2));
x = x ./ std(x, 0, 2);
end
