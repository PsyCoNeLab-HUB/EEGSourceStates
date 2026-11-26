function tests = test_state_pooled
%TEST_STATE_POOLED State matrices pooled over all the samples of each state's windows (S.state_matrix = 'pooled').
%   state_pooled_matrices against FieldTrip's ft_connectivity_wpli (wPLI over
%   'trials' made of each sample's cross-spectrum) and against the formulas
%   of PLV, PLI and ciPLV over the same samples; states without windows;
%   windows in no state; the bias of short windows removed for independent
%   signals; the Mean* features of extract_GT_metrics and
%   extract_language_GT_metrics taken from the pooled matrices while the
%   SDs and CVs stay those of the windows.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
S = setup_toolboxes(dev_settings());
S.band_ref = [];
tc.TestData.S = S;
tc.TestData.dir = tempname;
mkdir(tc.TestData.dir);
end

function teardownOnce(tc)
if isfolder(tc.TestData.dir), rmdir(tc.TestData.dir, 's'); end
end

function test_wpli_equals_fieldtrip_over_each_states_samples(tc)
assumeTrue(tc, exist('ft_connectivity_wpli', 'file') == 2, 'FieldTrip is not on the path');
S = tc.TestData.S;
S.conn = {'wpli'};  S.co = 1;
fs = 128;  n = 60 * fs;
rs = RandStream('mt19937ar', 'Seed', 11);
X = coupled_alpha(rs, 5, n, fs);
[cf, sf, Z, info] = stage1_files(tc, S, X, fs, 'wpli');
nw = numel(info.windows{1}.first_sample);
lab = randi(rs, 3, nw, 2);
lab(1:7, 2) = 0;                                         % windows in no state (second label set)
[P, chk] = state_pooled_matrices(cf, sf, lab, 3, S, 1);
verifyLessThan(tc, chk, 1e-6);                           % stage 1's first window again
[ii, jj] = find(tril(true(5), -1));
for q = 1:2
    for c = 1:3
        m = union_mask(info.windows{1}, lab(:, q) == c, size(Z, 2));
        trials = (Z(ii, m) .* conj(Z(jj, m))).';         % samples x edges: FieldTrip's repetitions
        ref = ft_connectivity_wpli(trials, 'debias', false, 'dojack', false);
        got = arrayfun(@(e) P(ii(e), jj(e), c, q), 1:numel(ii));
        verifyEqual(tc, got(:), abs(double(ref(:))), 'AbsTol', 1e-12);   % FieldTrip keeps the sign
        verifyEqual(tc, P(:, :, c, q), P(:, :, c, q)', 'AbsTol', 0);   % symmetric
        verifyEqual(tc, diag(P(:, :, c, q)), zeros(5, 1));
    end
end
end

function test_plv_pli_ciplv_equal_their_formulas(tc)
S = tc.TestData.S;
fs = 128;  n = 40 * fs;
rs = RandStream('mt19937ar', 'Seed', 12);
X = coupled_alpha(rs, 4, n, fs);
[ii, jj] = find(tril(true(4), -1));
for conn = ["plv", "pli", "ciplv"]
    S.conn = {char(conn)};  S.co = 1;
    [cf, sf, Z, info] = stage1_files(tc, S, X, fs, char(conn));
    nw = numel(info.windows{1}.first_sample);
    lab = randi(rs, 2, nw, 1);
    [P, chk] = state_pooled_matrices(cf, sf, lab, 2, S, 1);
    verifyLessThan(tc, chk, 1e-6);
    for c = 1:2
        m = union_mask(info.windows{1}, lab == c, size(Z, 2));
        for e = 1:numel(ii)
            zi = Z(ii(e), m);  zj = Z(jj(e), m);
            d = (zi ./ abs(zi)) .* conj(zj ./ abs(zj));
            switch conn
                case "plv", ref = abs(mean(d));
                case "pli", ref = abs(mean(sign(imag(zi .* conj(zj)))));
                case "ciplv", p = mean(d); ref = abs(imag(p)) / sqrt(1 - real(p) ^ 2);
            end
            verifyEqual(tc, P(ii(e), jj(e), c), ref, 'AbsTol', 1e-12, char(conn));
        end
    end
end
end

function test_state_without_windows_is_nan(tc)
S = tc.TestData.S;
S.conn = {'wpli'};  S.co = 1;
fs = 128;  n = 30 * fs;
rs = RandStream('mt19937ar', 'Seed', 13);
[cf, sf, ~, info] = stage1_files(tc, S, coupled_alpha(rs, 3, n, fs), fs, 'wpli');
nw = numel(info.windows{1}.first_sample);
lab = 1 + mod((1:nw)', 2);                               % states 1 and 2 only
P = state_pooled_matrices(cf, sf, lab, 3, S, 1);
B = P(:, :, 3);
verifyTrue(tc, all(isnan(B(~eye(3)))));
verifyEqual(tc, diag(B), zeros(3, 1));
verifyTrue(tc, all(isfinite(P(:, :, 1:2)), 'all'));
end

function test_pooling_removes_the_short_window_bias(tc)
% independent alpha signals: the mean of 0.6 s window wPLI is about 0.5
% without coupling; one estimate over the same samples is close to 0
S = tc.TestData.S;
S.conn = {'wpli'};  S.co = 1;
fs = 128;  n = 120 * fs;
rs = RandStream('mt19937ar', 'Seed', 14);
X = alpha_noise(rs, 6, n, fs) + 0.05 * randn(rs, 6, n);
[cf, sf, ~, info] = stage1_files(tc, S, X, fs, 'wpli');
M = load(cf, 'cmats');
nw = numel(info.windows{1}.first_sample);
P = state_pooled_matrices(cf, sf, ones(nw, 1), 1, S, 1);
low = tril(true(6), -1);
A = squeeze(mean(double(M.cmats{1}), 1));
log(tc, 1, sprintf('independent alpha, 120 s: mean of %d windows %.3f, pooled %.3f', nw, mean(A(low)), mean(P(low))));
verifyGreaterThan(tc, mean(A(low)), 0.3);
verifyLessThan(tc, mean(P(low)), 0.12);
end

function test_wrong_measure_or_labels_stop(tc)
S = tc.TestData.S;
S.conn = {'wpli'};  S.co = 1;
fs = 128;  n = 20 * fs;
rs = RandStream('mt19937ar', 'Seed', 15);
[cf, sf, ~, info] = stage1_files(tc, S, coupled_alpha(rs, 3, n, fs), fs, 'wpli');
nw = numel(info.windows{1}.first_sample);
verifyError(tc, @() state_pooled_matrices(cf, sf, ones(nw + 1, 1), 1, S, 1), 'state_pooled_matrices:labels');
S2 = S;  S2.conn = {'aec'};
verifyError(tc, @() state_pooled_matrices(cf, sf, ones(nw, 1), 1, S2, 1), 'state_pooled_matrices:measure');
end

function test_graph_features_take_the_pooled_matrices(tc)
rs = RandStream('mt19937ar', 'Seed', 16);
n = 8;  nw = 40;  k = 3;
W = zeros(n, n, nw);
for w = 1:nw
    A = rand(rs, n);  A = triu(A, 1);  W(:, :, w) = A + A';
end
lab = 1 + mod((0:nw - 1)', 2);                           % state 3 without windows
Pm = zeros(n, n, k);
for c = 1:2
    A = rand(rs, n);  A = triu(A, 1);  Pm(:, :, c) = A + A';
end
B = nan(n);  B(1:n + 1:end) = 0;  Pm(:, :, 3) = B;
opt = struct('cCAT', k);
r0 = extract_GT_metrics(opt, {lab}, zeros(n, n, k), {W}, 1);
opt.pooled = {Pm};
r1 = extract_GT_metrics(opt, {lab}, zeros(n, n, k), {W}, 1);
G = gt_window_metrics(Pm(:, :, 1:2));
verifyEqual(tc, r1.MeanStrength{1}(1:2), G.strength', 'AbsTol', 1e-12);
verifyEqual(tc, r1.MeanClustCoeff{1}(1:2), G.clustering', 'AbsTol', 1e-12);
verifyEqual(tc, r1.MeanCPL{1}(1:2), G.path_length', 'AbsTol', 1e-12);
verifyTrue(tc, isnan(r1.MeanStrength{1}(3)));
for f = {'StrengthStdDev', 'StrengthCoeffVar', 'ClustCoeffStdDev', 'ClustCoeffCoeffVar', 'CPLStdDev', 'CPLCoeffVar'}
    verifyEqual(tc, r1.(f{1}){1}, r0.(f{1}){1}, f{1});  % the windows' spread, unchanged
end
end

function test_language_features_take_the_pooled_matrices(tc)
root = fileparts(fileparts(mfilename('fullpath')));
file = fullfile(root, '4- Analysis', 'DK_atlas_and_core_and_extended_language_networks_EXTENDED_LISTS.xlsx');
assumeTrue(tc, isfile(file), 'the language spreadsheet is not there');
T = readtable(file, 'VariableNamingRule', 'preserve');
labels = regexprep(cellstr(string(T.('ROI/parcel'))), '^([lr])\.(.*)$', '$2 ${upper($1)}');
n = numel(labels);
rs = RandStream('mt19937ar', 'Seed', 17);
nw = 20;  k = 2;
W = zeros(n, n, nw);
for w = 1:nw
    A = rand(rs, n);  A = triu(A, 1);  W(:, :, w) = A + A';
end
lab = 1 + mod((0:nw - 1)', 2);
Pm = zeros(n, n, k);
for c = 1:k
    A = rand(rs, n);  A = triu(A, 1);  Pm(:, :, c) = A + A';
end
opt = struct('cCAT', k, 'language_file', file);
r0 = extract_language_GT_metrics(opt, {lab}, Pm, {W}, 1, labels);
Wc = Pm(:, :, lab);                                      % every window a copy of its state's pooled matrix:
r1 = extract_language_GT_metrics(opt, {lab}, Pm, {Wc}, 1, labels);   % the window means are its values
verifyEqual(tc, r1.MeanStrLang{1}, r1.MapsStrLang(:)', 'AbsTol', 1e-12);
opt.pooled = {Pm};
r2 = extract_language_GT_metrics(opt, {lab}, Pm, {W}, 1, labels);
for f = {'MeanStrLang', 'MeanPercStrLang', 'MeanLILang', 'MeanStrExtLang'}
    verifyEqual(tc, r2.(f{1}){1}, r1.(f{1}){1}, 'AbsTol', 1e-12, f{1});
end
for f = {'StrStdDevLang', 'StrCoeffVarLang', 'LIStdDevLang', 'LICoeffVarLang'}
    verifyEqual(tc, r2.(f{1}){1}, r0.(f{1}){1}, f{1});  % the windows' spread, unchanged
end
end

% ---------------------------------------------------------------------------

function [cf, sf, Z, info] = stage1_files(tc, S, X, fs, conn)
% a recording's stage 1 outputs as the pipeline writes them (cmats and info;
% the region time series), made with stage 1's own functions
S.conn = {conn};
segments = [1, size(X, 2)];
[y, seg] = bandpass_pieces(X, fs, 8, 12, segments, 0, S);
[cmats, ~, ~, info] = get_all_connectivity_mats(y, fs, 8, 12, seg, S);
info.band_hz = [8 12];
info.segments = seg;
info.srate = fs;
name = sprintf('rec%d', randi(1e9));
cf = fullfile(tc.TestData.dir, [name '_cmats.mat']);
save(cf, 'cmats', 'info');
src_data = X;  srate = fs;  onset_s = 0;  %#ok<NASGU>
sf = fullfile(tc.TestData.dir, [name '_scouts.mat']);
save(sf, 'src_data', 'srate', 'segments', 'onset_s');
Z = connectivity.analytic_signal(y, seg);
end

function m = union_mask(w, in, n)
% the samples of the windows IN (each sample once)
m = false(1, n);
for t = double(w.first_sample(in(:)'))
    m(t:t + double(w.samples) - 1) = true;
end
end

function X = coupled_alpha(rs, k, n, fs)
% alpha signals with lagged coupling to a common source (0-3 samples)
s = alpha_noise(rs, 1, n, fs);
X = zeros(k, n);
for r = 1:k
    X(r, :) = 0.6 * circshift(s, r - 1) + 0.8 * alpha_noise(rs, 1, n, fs) + 0.05 * randn(rs, 1, n);
end
end

function x = alpha_noise(rs, k, n, fs)
% Gaussian noise shaped to an alpha peak at 10 Hz (SD 1.5 Hz), unit variance
x = randn(rs, k, n);
f = (0:n - 1) * fs / n;
f = min(f, fs - f);
g = exp(-0.5 * ((f - 10) / 1.5) .^ 2);
x = real(ifft(fft(x, [], 2) .* g, [], 2));
x = x ./ std(x, 0, 2);
end
