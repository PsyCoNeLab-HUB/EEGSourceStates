function tests = test_window_measures
%TEST_WINDOW_MEASURES Tests of the window measures and of the split-half reliability (stage 4).
%   From the pipeline folder:  results = runtests('tests/test_window_measures.m')
%   Synthetic recordings only: window_measures_summary (the measures in each
%   state, power and connectivity; each region's power in each state) and
%   split_half_reliability.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, '4- Analysis'), fullfile(root, '4- Analysis', 'fun'));
tc.TestData.rs = RandStream('mt19937ar', 'Seed', 3);
end

function test_states_that_follow_power_and_not_muscle(tc)
% power higher in state 1, muscle independent of the states, connectivity
% following power: eta2 and z find the first, not the second
rs = tc.TestData.rs;
K = 3;  nw = 400;
R = struct('F', {}, 'names', {}, 'conn', {}, 'labels', {});
for s = 1:8
    l = randi(rs, K, nw, 1);
    power = -8 + 0.1 * randn(rs) + (l == 1) * 1 + 0.5 * randn(rs, nw, 1);
    muscle = -10 + 0.5 * randn(rs, nw, 1);
    conn = 0.5 + 0.05 * (power - mean(power)) + 0.01 * randn(rs, nw, 1);
    R(s) = struct('F', [power, muscle], 'names', {["power", "muscle"]}, 'conn', conn, 'labels', l);
end
[P, BS] = window_measures_summary(R, K, 10);
verifyEqual(tc, height(P), 8);
verifyTrue(tc, all(ismember({'mean_power', 'sd_power', 'mean_muscle', 'sd_muscle', 'r_power_conn', 'resid_sd_conn'}, ...
    P.Properties.VariableNames)));
e = @(m) BS.eta2(find(BS.measure == m, 1));
verifyGreaterThan(tc, e("power"), 0.3);
verifyLessThan(tc, e("muscle"), 0.02);
z1 = BS(BS.measure == "power" & BS.state == 1, :);
verifyGreaterThan(tc, z1.z, 0.8);
verifyGreaterThan(tc, z1.t, 10);
verifyEqual(tc, z1.n, 8);
verifyLessThan(tc, max(abs(BS.t(BS.measure == "muscle"))), 4);
verifyGreaterThan(tc, min(P.r_power_conn), 0.9);
verifyLessThan(tc, max(P.resid_sd_conn ./ P.sd_power), 0.05);   % the SD of conn left after power: its noise
end

function test_region_power_in_each_state(tc)
% each region's power in each state (BR): a region planted stronger in
% state 2 has the largest z there; every region's rows equal those of BS
% for the same values given as a measure; one set of rows per group
rs = tc.TestData.rs;
K = 3;  nw = 300;  nr = 6;
R = struct('F', {}, 'names', {}, 'conn', {}, 'labels', {}, 'Preg', {}, 'group', {});
for s = 1:10
    l = randi(rs, K, nw, 1);
    X = -9 + 0.3 * randn(rs, nw, nr);
    X(:, 4) = X(:, 4) + 0.6 * (l == 2);                        % region 4 in state 2
    grp = "control";  if s > 5, grp = "patient"; end
    R(s) = struct('F', mean(X, 2), 'names', "power", 'conn', randn(rs, nw, 1), 'labels', l, 'Preg', X, 'group', grp);
end
[~, BS, BR] = window_measures_summary(R, K, 10);
verifyEqual(tc, height(BR), nr * K * 3);                       % all, control, patient
verifyEqual(tc, unique(BR.group, 'stable'), ["all"; "control"; "patient"]);
A = BR(BR.group == "all", :);
[~, i] = max(A.z);
verifyEqual(tc, [A.region(i), A.state(i)], [4 2]);
verifyGreaterThan(tc, A.eta2(A.region == 4 & A.state == 1), 5 * max(A.eta2(A.region ~= 4)));
verifyEqual(tc, BR.n(BR.group == "patient" & BR.region == 4 & BR.state == 2), 5);
for j = [1 4]                                                  % the same as BS for that region's values
    Rj = rmfield(R, {'Preg', 'group'});
    for s = 1:numel(Rj), Rj(s).F = R(s).Preg(:, j); end
    [~, Bj] = window_measures_summary(Rj, K, 10);
    Aj = A(A.region == j, :);
    verifyEqual(tc, Aj.z, Bj.z, 'AbsTol', 1e-12);
    verifyEqual(tc, Aj.t, Bj.t, 'AbsTol', 1e-10);
    verifyEqual(tc, Aj.n, Bj.n);
    verifyEqual(tc, Aj.eta2, Bj.eta2, 'AbsTol', 1e-12);
end
verifyEqual(tc, BS.measure(1), "power");
end

function test_states_in_few_recordings_are_not_described(tc)
% a state with min_windows windows in fewer than a quarter of the
% recordings (at least 3) is not described: z and t NaN, described false,
% n kept; the regions alike
rs = tc.TestData.rs;
K = 3;  nw = 100;
R = struct('F', {}, 'names', {}, 'conn', {}, 'labels', {}, 'Preg', {}, 'group', {});
for s = 1:12
    l = randi(rs, 2, nw, 1);                                   % states 1 and 2 everywhere
    if s <= 2, l(1:20) = 3; end                                % state 3 in 2 recordings only
    X = -9 + 0.3 * randn(rs, nw, 4);
    R(s) = struct('F', mean(X, 2), 'names', "power", 'conn', randn(rs, nw, 1), 'labels', l, 'Preg', X, 'group', "control");
end
[~, BS, BR, min_rec] = window_measures_summary(R, K, 10);
verifyEqual(tc, min_rec, 3);
verifyEqual(tc, BS.n', [12 12 2]);
verifyEqual(tc, BS.described', [true true false]);
verifyTrue(tc, all(isnan([BS.z(3), BS.t(3)])));
verifyTrue(tc, ~any(isnan(BS.z(1:2))));
A = BR(BR.group == "all", :);
verifyTrue(tc, all(isnan(A.z(A.state == 3))) && ~any(A.described(A.state == 3)));
verifyEqual(tc, A.n(A.state == 3), repmat(2, 4, 1));
verifyTrue(tc, all(A.described(A.state < 3)));
end

function test_summary_without_states(tc)
rs = tc.TestData.rs;
R = struct('F', {randn(rs, 50, 1), randn(rs, 60, 1)}, 'names', {"power", "power"}, ...
    'conn', {randn(rs, 50, 1), randn(rs, 60, 1)}, 'labels', {[], []});
[P, BS] = window_measures_summary(R, [], 10);
verifyEqual(tc, height(P), 2);
verifyEmpty(tc, BS);
end

function test_split_half_reliability_of_recording_profiles(tc)
% each recording visits the states in its own proportions: coverage is
% reliable; when every recording has the same proportions it is not
rs = tc.TestData.rs;
n = 40;  K = 3;  nw = 600;  step = 0.3;
t = (0:nw - 1)' * step + 0.3;
labels = cell(n, 1);  same = cell(n, 1);  conn = cell(n, 1);  centre = repmat({t}, n, 1);
for s = 1:n
    p = rand(rs, 1, K) .^ 2;  p = p / sum(p);
    labels{s} = discretize(rand(rs, nw, 1), [0, cumsum(p)]);
    same{s} = randi(rs, K, nw, 1);
    conn{s} = 0.5 + (0.02 + 0.08 * rand(rs)) * randn(rs, nw, 1);   % each recording its own SD
end
T = split_half_reliability(labels, centre, K, conn, 10);
cov = T(T.measure == "coverage", :);
verifyEqual(tc, cov.n, repmat(n, K, 1));
verifyGreaterThan(tc, min(cov.r_sb), 0.9);
verifyGreaterThan(tc, T.r_sb(T.measure == "sd_conn"), 0.9);
sb = T.r;  sb(T.r > 0) = 2 * T.r(T.r > 0) ./ (1 + T.r(T.r > 0));   % Spearman-Brown for r > 0 only
verifyEqual(tc, T.r_sb, sb, 'AbsTol', 1e-12);
T0 = split_half_reliability(same, centre, K, {}, 10);
verifyLessThan(tc, max(abs(T0.r_sb(T0.measure == "coverage"))), 0.6);
verifyFalse(tc, any(T0.measure == "sd_conn"));
end

function test_split_half_reliability_cuts_runs_at_block_edges(tc)
% runs end at the block edges: one state throughout gives runs of one block
% (40 windows) and one entry per block; a state never in a half has no
% duration there
t = (0:199)' * 0.25 + 0.125;                            % 50 s, 40 windows per 10 s block
[~, H] = split_half_reliability({ones(200, 1)}, {t}, 1, {}, 10);
verifyEqual(tc, squeeze(H.duration), [40; 40]);
verifyEqual(tc, squeeze(H.occurrence), [3 / 0.5; 2 / (1 / 3)], 'AbsTol', 1e-9);   % blocks 0, 2, 4 and 1, 3
b = floor(t / 10);
[T, H] = split_half_reliability({mod(b, 2) + 1}, {t}, 2, {}, 10);   % state 1 in even blocks, 2 in odd
verifyEqual(tc, squeeze(H.coverage(1, 1, :)), [1; 0]);
verifyTrue(tc, isnan(H.duration(1, 1, 2)));
verifyEqual(tc, T.n(T.measure == "duration"), [0; 0]);
verifyError(tc, @() split_half_reliability({ones(10, 1)}, {t}, 1, {}, 10), 'split_half_reliability:windows');
end

function test_split_half_reliability_of_a_negative_r(tc)
% halves that disagree (each recording in state 1 for a share p of its even
% blocks and 1 - p of its odd ones: r = -1): Spearman-Brown, 2r / (1 + r),
% would give -Inf here and -3 for r = -0.6, so r <= 0 is given unchanged
t = (0:199)' * 0.25 + 0.125;                            % 5 blocks of 10 s, 40 windows each
b = floor(t / 10);
labels = cell(10, 1);
for s = 1:10
    lab = 2 * ones(200, 1);
    for k = 0:4
        w = find(b == k);
        p = s / 11;
        if mod(k, 2), p = 1 - p; end
        lab(w(1:round(p * 40))) = 1;
    end
    labels{s} = lab;
end
T = split_half_reliability(labels, repmat({t}, 10, 1), 2, {}, 10);
c = T(T.measure == "coverage", :);
verifyLessThan(tc, c.r, -0.99);
verifyEqual(tc, c.r_sb, c.r);
end
