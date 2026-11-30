function tests = test_psd
%TEST_PSD The PSD analysis (stage 2, run_psd_analysis): spectra, measures, clusters, a planted difference.
%   From the pipeline folder:  results = runtests('tests/test_psd.m')
%   - psd_welch against signals of known power (a sine, white noise) and
%     pwelch;
%   - psd_specparam and psd_measures against spectra of known exponent,
%     offset and alpha peak; a peak narrower than two frequency bins is
%     fitted no narrower; bands anchored on the IAF;
%   - cluster_perm_test: a planted cluster found, none under the null, the
%     signs apart, columns not tested left out; the same clusters, sums
%     and p as FieldTrip's own clusterstat (the installed FieldTrip's
%     private/clusterstat.m, findcluster.m and combineClusters.m, copied
%     to a temporary folder), on the same permutations;
%   - the neighbours of channels and regions (Brainstorm's VertConn and the
%     triangles of the cortex give the same region pairs);
%   - psd_source_signals equal to stage 1's region time series (src_data of
%     Scouts_*.mat) for a recording of static_test_recordings;
%   - psd_point_spread: values worked out by hand; on the template head,
%     the rank of each region's own signal for a source at its centre
%     simulated through psd_source_signals, the other values from the
%     regions' operators and the leadfield along the normals;
%   - psd_cross_spectra: its diagonal equal to psd_welch, the whole matrix
%     to MATLAB's cpsd of each piece;
%   - psd_vertex_spectra: every source's PSD equal to psd_welch of its
%     signal (eLORETA, wMNE, LCMV; normal and free orientation), eLORETA's
%     equal to FieldTrip's ft_inverse_eloreta on the cross-spectra and to
%     Brainstorm's PSD of a source map and of a scout ('after'), each
%     region's signal power at most the mean of its sources' power;
%   - the settings S.psd (defaults, errors);
%   - S.psd.channel_share: two recordings lacking a channel each; with 1
%     both channels are left out, with 0.9 kept (NaN in the recording that
%     lacks it, tested on 15 recordings, out of the clusters), and the
%     tests, clusters and neighbours of the other channels are those of 1;
%   - the whole step on simulated recordings (8 controls, 8 patients, the
%     64 channels of static_test_recordings' cap, 60 s at 256 Hz) whose
%     patients have a stronger alpha rhythm in the occipital regions and a
%     score that follows it: the posterior channels and occipital regions
%     must differ (tests or clusters), more than the frontal ones; the
%     score must correlate there; beta2 (20-30 Hz), not planted, must not;
%     the region check (region_power_check.csv) and the sources' maps
%     (vertex_values_<inverse>.mat: the largest g in the occipital
%     sources, g as hedges_g); S.psd.region_spectra = 'vertex_mean' from
%     the same kept spectra; the settings stored when the step starts, so
%     a run with other settings stops over the outputs of a run that did
%     not finish too;
%   - psd_partial_values (the scatter plots of the clusters of a
%     correlation): the r drawn is the partial r on the covariates the test
%     used, on the set's subjects;
%   - the figures take the recordings of the tests only (psd_groups,
%     psd_partial_values: a group of S.groups); psd_figures on made-up
%     values of a paired and a group x change comparison.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'simulation'));
addpath(stage_folder(root, 'PSD analysis'));
S = static_test_settings();
S.parallel = false;
tc.TestData.S = setup_toolboxes(S);
tc.TestData.root = root;
end

function test_welch_scaling(tc)
fs = 250;  t = (0:fs * 120 - 1) / fs;
rs = RandStream('mrg32k3a', 'Seed', 1);
x = [2 * sin(2 * pi * 10 * t) + randn(rs, size(t)); randn(rs, size(t))];
[P, f, n, nu] = psd_welch(x, fs, [1 numel(t)], 4, 0.5, [0 fs / 2]);
verifyEqual(tc, n, 59);                                   % 120 s in 4 s segments, 50% overlap
verifyEqual(tc, nu, numel(t));                            % every sample inside a segment
verifyEqual(tc, f(2) - f(1), 0.25, 'AbsTol', 1e-12);
verifyEqual(tc, trapz(f, P(2, :)), 1, 'RelTol', 0.02);    % white noise: its variance
verifyEqual(tc, trapz(f, P(1, :)), 3, 'RelTol', 0.02);    % + a sine of amplitude 2: variance 2
in = f >= 8 & f <= 12;
verifyEqual(tc, trapz(f(in), P(1, in)) - trapz(f(in), P(2, in)), 2, 'RelTol', 0.03);
[~, ~, n2, nu2] = psd_welch(x, fs, [1 2000; 2001 numel(t)], 4, 0.5, [1 45]);   % no segment across a cut
verifyEqual(tc, n2, 3 + 55);
verifyEqual(tc, nu2, (2 * 500 + 1000) + (54 * 500 + 1000));   % both pieces fill their segments
[~, ~, n3, nu3] = psd_welch(x, fs, [1 900; 901 numel(t)], 4, 0.5, [1 45]);   % a piece shorter than a segment
verifyEqual(tc, [n3, nu3], [57, 56 * 500 + 1000]);          % its 900 samples and the last 100 unused
Pr = pwelch(x' - mean(x', 1), hann(1000), 500, 1000, fs);   % one piece: pwelch itself
verifyEqual(tc, P, Pr', 'RelTol', 1e-12);
verifyError(tc, @() psd_welch(x, fs, [1 500], 4, 0.5, [1 45]), 'psd_welch:pieces');
end

function test_specparam_and_measures(tc)
S = tc.TestData.S;
f = 1:0.25:45;
ap = 2 - 1.5 * log10(f);
P = [10 .^ (ap + 0.6 * exp(-(f - 10) .^ 2 / 2)); 10 .^ ap; 10 .^ (ap + 0.1 * (f >= 8 & f <= 11))];
fit = psd_specparam(f, P, [2 40]);
verifyEqual(tc, fit.exponent(1:2), [1.5; 1.5], 'AbsTol', 0.01);
verifyEqual(tc, fit.offset(1:2), [2; 2], 'AbsTol', 0.01);
verifyEqual(tc, fit.peaks{1}(1, 1:2), [10, 0.6], 'AbsTol', 0.02);
verifyEmpty(tc, fit.peaks{2});
verifyTrue(tc, all(isnan(fit.ap(:, f < 2 | f > 40)), 'all'));
verifyEqual(tc, fit.max_peaks, 3);
f2 = 1:0.5:45;  P2 = 10 .^ (2 - 1.5 * log10(f2) + 0.6 * exp(-(f2 - 10) .^ 2 / 2));
fit2 = psd_specparam(f2, P2, [2 40]);                       % 0.5 Hz bins: peaks at least 1 Hz wide (2 SD)
verifyGreaterThanOrEqual(tc, fit2.peaks{1}(:, 3), 0.5 - 1e-6);
M = psd_measures(f, P, fit, S.psd, NaN, S.iaf);
verifyEqual(tc, M.n_peaks(2), 0);
verifyGreaterThanOrEqual(tc, M.n_peaks(1), 1);
verifyFalse(tc, any(M.peaks_at_limit(1:2)));
b = @(name) find(strcmp({S.psd.bands.name}, name));
verifyEqual(tc, M.alpha_frequency(1), 10, 'AbsTol', 0.02);    % the peak
verifyTrue(tc, M.alpha_peak(1));
verifyTrue(tc, isnan(M.alpha_frequency(2)));                  % pure 1/f: no alpha frequency
verifyTrue(tc, isnan(M.alpha_cog(2)));                        % nor a centre of gravity
verifyEqual(tc, M.alpha_cog(1), 10, 'AbsTol', 0.25);         % below the peak: power above the 1/f fit,
                                                              % larger below 10 Hz (9.89 here)
verifyEqual(tc, M.alpha_cog(3), 9.5, 'AbsTol', 0.5);         % a plateau: its centre of gravity
if M.alpha_peak(3)                                            % the frequency only when a peak is fitted
    verifyEqual(tc, M.alpha_frequency(3), 9.5, 'AbsTol', 0.5);
else
    verifyTrue(tc, isnan(M.alpha_frequency(3)));
end
verifyGreaterThan(tc, M.periodic(1, b('alpha')), 0.2);
verifyEqual(tc, M.periodic(2, :), zeros(1, numel(S.psd.bands)), 'AbsTol', 0.01);
% adjacent bands add up; relative power is a share of 1-30 Hz
pw = 10 .^ M.absolute;
verifyEqual(tc, pw(:, b('alpha1')) + pw(:, b('alpha2')), pw(:, b('alpha')), 'RelTol', 1e-10);
verifyEqual(tc, sum(M.relative(:, [b('delta'), b('theta'), b('alpha'), b('beta')]), 2), [100; 100; 100], 'AbsTol', 1e-8);
in = f >= 7 & f <= 13;
verifyEqual(tc, pw(2, b('alpha')), trapz(f(in), P(2, in)), 'RelTol', 1e-12);
% a band anchored on the IAF: this recording's edges, or NaN without an IAF
o = S.psd;
o.bands(end + 1) = struct('name', 'alpha_iaf', 'fmin', 'iaf-bins', 'fmax', 'iaf+bins');
M0 = psd_measures(f, P, fit, o, NaN, S.iaf);
verifyTrue(tc, all(isnan(M0.absolute(:, end))));
M1 = psd_measures(f, P, fit, o, 9.5, S.iaf);
verifyEqual(tc, M1.edges(end, :), [7.5 11.5]);
in = f >= 7.5 & f <= 11.5;
verifyEqual(tc, 10 .^ M1.absolute(2, end), trapz(f(in), P(2, in)), 'RelTol', 1e-12);
end

function test_fits_below_min_r2_left_out(tc)
% S.psd.min_r2: the measures of a poor fit NaN, the band powers kept
S = tc.TestData.S;
f = 1:0.25:45;
ap = 2 - 1.5 * log10(f);
P = [10 .^ (ap + 0.6 * exp(-(f - 10) .^ 2 / 2)); 10 .^ (ap + 0.5 * exp(-(f - 10.5) .^ 2 / 2)); 10 .^ ap];
fit = psd_specparam(f, P, [2 40]);
fit.r2 = [0.95; 0.5; 0.85];                                   % the second fit poor
verifyEmpty(tc, S.psd.min_r2);                                % default: every fit used
M = psd_measures(f, P, fit, S.psd, NaN, S.iaf);
verifyFalse(tc, any(M.fit_excluded));
o = S.psd;  o.min_r2 = 0.8;
G = psd_measures(f, P, fit, o, NaN, S.iaf);
verifyEqual(tc, G.fit_excluded, [false; true; false]);
for name = {'exponent', 'offset', 'alpha_frequency', 'alpha_cog'}
    verifyTrue(tc, isnan(G.(name{1})(2)), name{1});
    verifyEqual(tc, G.(name{1})([1 3]), M.(name{1})([1 3]), name{1});
end
verifyTrue(tc, all(isnan(G.periodic(2, :))));
verifyFalse(tc, G.alpha_peak(2));
verifyTrue(tc, M.alpha_peak(2));
verifyEqual(tc, G.periodic([1 3], :), M.periodic([1 3], :));
verifyEqual(tc, G.absolute, M.absolute);                      % not from the fit: kept
verifyEqual(tc, G.relative, M.relative);
verifyEqual(tc, G.fit_r2, M.fit_r2);
for v = {1, 0, -0.2, 'a', [0.5 0.6], NaN}                    % between 0 and 1, or []
    S2 = S;  S2.psd = struct('min_r2', v);
    verifyError(tc, @() check_settings(S2), 'check_settings:psd');
end
S2 = S;  S2.psd = struct('min_r2', 0.8);
verifyEqual(tc, getfield(check_settings(S2), 'psd', 'min_r2'), 0.8); %#ok<GFLD>
% a run made before the setting existed: [] the same, a value a change
A = struct('psd', struct('n_perm', []));
verifyEmpty(tc, settings_changes(A, struct('psd', struct('n_perm', [], 'min_r2', []))));
verifyEqual(tc, settings_changes(A, struct('psd', struct('n_perm', [], 'min_r2', 0.8))), {'psd.min_r2'});
verifyEqual(tc, settings_changes(struct('psd', struct('min_r2', 0.8)), A), {'psd.min_r2'});
verifyEmpty(tc, settings_changes(struct('min_r2', 0.8), struct()));   % only as a field of S.psd
end

function test_peak_width_floor_of_two_bins(tc)
% a peak is at least two frequency bins wide (2 SD): on 0.5-Hz bins (2-s
% segments) an alpha peak of SD 0.3 Hz on a 1/f spectrum is fitted with an
% SD of at least 0.5 Hz, not near 0.3 Hz as Brainstorm's own lower limit
% (0.5 Hz wide, SD 0.25) allows. The constrained fit (fmincon) keeps the
% peak, at least that wide; the unconstrained one (fminsearch, without the
% Optimization Toolbox) drops a peak fitted beyond the limits, so it may
% keep no peak at all
f = 1:0.5:45;
P = 10 .^ (2 - 1.5 * log10(f) + 0.6 * exp(-(f - 10) .^ 2 / (2 * 0.3 ^ 2)));
fit = psd_specparam(f, P, [2 40]);
pk = fit.peaks{1};
verifyTrue(tc, all(pk(:, 3) >= 0.5 - 1e-6), sprintf('%s: peaks %s', fit.optimisation, mat2str(pk, 3)));
if strcmp(fit.optimisation, 'fmincon')
    verifySize(tc, pk(abs(pk(:, 1) - 10) < 0.5, :), [1 3]);   % the alpha peak, kept
end
end

function test_periodic_lines_and_rising_spectra(tc)
% the periodic power is the mean from edge to edge, so a band is the
% width-weighted mean of its parts, also when anchored edges fall between
% grid points (the plain mean of the grid points inside is not); a narrow
% line is found and flagged, an alpha peak is not; a spectrum rising over
% the fit range gets a negative exponent and its own aperiodic curve
% (process_fooof returns |exponent|)
S = tc.TestData.S;
f = 1:0.25:45;
ap = 2 - 1.5 * log10(f);
P = [10 .^ (ap + 0.6 * exp(-(f - 9.8) .^ 2 / 2)); 10 .^ (ap + 0.4 * exp(-(f - 6) .^ 2 / 4))];
fit = psd_specparam(f, P, [2 40]);
o = S.psd;
o.bands = struct('name', {'a', 'a1', 'a2', 'w', 'w1', 'w2'}, 'fmin', {'iaf-2', 'iaf-2', 'iaf', 7, 7, 8.6}, ...
    'fmax', {'iaf+2', 'iaf', 'iaf+2', 13, 8.6, 13});
M = psd_measures(f, P, fit, o, 9.63, S.iaf);           % edges 7.63, 9.63, 11.63: between grid points
verifyEqual(tc, M.periodic(:, 1), (M.periodic(:, 2) + M.periodic(:, 3)) / 2, 'AbsTol', 1e-12);
verifyEqual(tc, M.periodic(:, 4), (1.6 * M.periodic(:, 5) + 4.4 * M.periodic(:, 6)) / 6, 'AbsTol', 1e-12);
% lines: a 25 Hz line 10 times its bin, an alpha peak and a narrow one (SD 0.35 Hz)
Q = [10 .^ ap; 10 .^ ap; 10 .^ (ap + 1.2 * exp(-(f - 10) .^ 2 / (2 * 0.35 ^ 2)))];
Q(1, f == 25) = 10 * Q(1, f == 25);
[hz, ratio, flagged, nu] = psd_line_check(f, Q(1, :));
verifyEqual(tc, hz, 25);
verifyEqual(tc, ratio, 10, 'RelTol', 0.05);
verifyTrue(tc, flagged);
verifyEqual(tc, nu, 1);
for k = 2:3
    [hz, ratio, flagged, nu] = psd_line_check(f, Q(k, :));
    verifyTrue(tc, isnan(hz) && ratio == 1 && ~flagged && nu == 0, sprintf('spectrum %d', k));
end
[~, ~, flagged, nu] = psd_line_check(f, Q);            % on the mean: diluted to about 4 times
verifyTrue(tc, flagged);
verifyEqual(tc, nu, 1);
% a spectrum rising over 2-40 Hz
up = 10 .^ (-1 + 0.8 * log10(f));
fr = psd_specparam(f, [up; 10 .^ ap], [2 40]);
verifyEqual(tc, fr.exponent, [-0.8; 1.5], 'AbsTol', 0.01);
in = f >= 2 & f <= 40;
verifyEqual(tc, fr.ap(1, in), log10(up(in)), 'AbsTol', 0.01);
Mr = psd_measures(f, up, fit_rows(fr, 1), S.psd, NaN, S.iaf);
verifyEqual(tc, Mr.periodic, zeros(1, numel(S.psd.bands)), 'AbsTol', 0.01);
% the mains: 'none' and '60' fit as '50' when no harmonic lies in 2-40 Hz
f2 = psd_specparam(f, P, [2 40], 'none');
f3 = psd_specparam(f, P, [2 40], '60');
verifyEqual(tc, [f2.exponent, f3.exponent], [fit.exponent, fit.exponent]);
end

function fit = fit_rows(fit, row)
for f = {'offset', 'exponent', 'r2', 'error'}, fit.(f{1}) = fit.(f{1})(row); end
fit.peaks = fit.peaks(row);  fit.ap = fit.ap(row, :);
end

function test_cluster_test(tc)
K = 20;  n = 30;
A = diag(true(K - 1, 1), 1);  A = A | A';                 % a line of 20 neighbours
g = [false(n, 1); true(n, 1)];
rs = RandStream('mrg32k3a', 'Seed', 2);
Y = randn(rs, 2 * n, K);
Y(g, 5:9) = Y(g, 5:9) + 1.2;                              % planted: 5 neighbours higher in B
Y(g, 14:15) = Y(g, 14:15) - 1.2;                          % and 2 lower
o = struct('n_perm', 2000, 'seed', 1, 'n_boot', 0);
[R, D] = perm_ancova_maxT(Y, g, [], o);
C = cluster_perm_test(D.t_obs, D.T, D.df, A, 0.05);
verifyEqual(tc, C.cluster(5:9), ones(5, 1));               % the largest cluster
verifyEqual(tc, C.cluster_sign(5:9), ones(5, 1));
verifyEqual(tc, C.cluster_size(5), 5);
verifyLessThan(tc, C.cluster_p(5), 0.01);
verifyEqual(tc, C.cluster_mass(5), sum(D.t_obs(5:9)), 'RelTol', 1e-12);   % a sum of z (perm_ancova_maxT gives z, as PALM)
verifyEqual(tc, D.t_obs, t_to_z(R.t', R.df'), 'RelTol', 1e-12);
verifyEqual(tc, unique(C.cluster_sign(14:15)), -1);       % the negative one, apart
verifyEqual(tc, D.df, inf(1, K));                         % z: the normal threshold
Y0 = randn(rs, 2 * n, K);                                 % the null: no small cluster p
[~, D0] = perm_ancova_maxT(Y0, g, [], o);
C0 = cluster_perm_test(D0.t_obs, D0.T, D0.df, A, 0.05);
verifyTrue(tc, all(C0.cluster_p(C0.cluster > 0) > 0.05));
Y(:, 7) = NaN;                                            % a column not tested splits the cluster
[~, D1] = perm_ancova_maxT(Y, g, [], o);
C1 = cluster_perm_test(D1.t_obs, D1.T, D1.df, A, 0.05);
verifyEqual(tc, C1.cluster(7), 0);
verifyNotEqual(tc, C1.cluster(6), C1.cluster(8));
% correlations: the z of t_hc3 on N - 2 - covariates degrees of freedom
x = randn(rs, 2 * n, 1);
Yc = randn(rs, 2 * n, K) + 0.8 * x .* ((1:K) >= 3 & (1:K) <= 6);
[Rc, Dc] = perm_partial_corr_maxT(Yc, x, [], struct('n_perm', 2000, 'seed', 1, 'type', 'Pearson'));
verifyEqual(tc, Dc.t_obs, t_to_z(Rc.t_hc3', 2 * n - 2), 'RelTol', 1e-10);
verifyEqual(tc, Dc.df, inf(1, K));
Cc = cluster_perm_test(Dc.t_obs, Dc.T, Dc.df, A, 0.05);
verifyEqual(tc, Cc.cluster(3:6), ones(4, 1));
verifyLessThan(tc, Cc.cluster_p(3), 0.01);
end

function test_paired_cluster_test(tc)
% a paired comparison's sign flips (perm_paired_maxT) in the cluster test:
% a planted within-subject change found as one cluster, none under the
% null; the observed z equal to the paired t as z on n - 1 df
K = 20;  n = 16;
A = diag(true(K - 1, 1), 1);  A = A | A';
rs = RandStream('mrg32k3a', 'Seed', 3);
Y0 = randn(rs, n, K);
Y1 = Y0 + 0.4 * randn(rs, n, K);
Y1(:, 5:9) = Y1(:, 5:9) + 0.6;
o = struct('n_perm', 2000, 'seed', 1, 'n_boot', 0);
[R, D] = perm_paired_maxT(Y1, Y0, [], o);
verifyEqual(tc, D.t_obs, t_to_z(R.t', R.df'), 'RelTol', 1e-12);
C = cluster_perm_test(D.t_obs, D.T, D.df, A, 0.05);
verifyEqual(tc, C.cluster(5:9), ones(5, 1));
verifyLessThan(tc, C.cluster_p(5), 0.01);
[~, Dn] = perm_paired_maxT(Y0 + 0.4 * randn(rs, n, K), Y0, [], o);
Cn = cluster_perm_test(Dn.t_obs, Dn.T, Dn.df, A, 0.05);
verifyTrue(tc, all(Cn.cluster_p(Cn.cluster > 0) > 0.05));
end

function test_groups_from_one_row_per_subject(tc)
% psd_groups from a subject table with one row per subject (S.table_id_field,
% S.wide_by) equal those from the same table written one row per recording
S = tc.TestData.S;
d = fullfile(tempname, 'data');
mkdir(d);
cw = onCleanup(@() rmdir(fileparts(d), 's'));
subj = compose("sub-%03d", (1:6)');
ids = [subj + "_T0"; subj + "_T1"];
for id = ids', writelines("x", fullfile(d, id + "_eo.set")); end
S.data = d;  S.file_pattern = {'*_eo.set'};  S.id_regexp = '^(.+?)_eo$';  S.id_column = 'ID';
S.results = fullfile(fileparts(d), 'results');
S.spectral_profile = false;  S.iaf_used = false;
S.group_column = 'group';  S.groups = {'control', 'patient'};
grp = [repmat("patient", 3, 1); repmat("control", 3, 1)];
S.comparisons = struct('name', {'T1 - T0', 'patient - control', 'patient - control at T0'}, ...
    'A', {{'time', '==', 'T1'}, {'group', '==', 'patient'}, {'group', '==', 'patient'; 'time', '==', 'T0'}}, ...
    'B', {{'time', '==', 'T0'}, {'group', '==', 'control'}, {'group', '==', 'control'; 'time', '==', 'T0'}}, ...
    'pair_by', {'subject', 'subject', ''}, 'change', {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}, {}}, ...
    'covariates', {{}, {}, {}});
L = table(ids, [subj; subj], [repmat("T0", 6, 1); repmat("T1", 6, 1)], [grp; grp], 'VariableNames', ...
    {'ID', 'subject', 'time', 'group'});
S1 = S;  S1.subs_info = fullfile(fileparts(d), 'long.csv');
writetable(L, S1.subs_info);
S2 = S;  S2.subs_info = fullfile(fileparts(d), 'subjects.csv');
writetable(table(subj, grp, 'VariableNames', {'ID', 'group'}), S2.subs_info);
S2.id_fields = '(?<subject>sub-\d+)_(?<time>T\d)';  S2.table_id_field = 'subject';
S1 = check_settings(S1);  S2 = check_settings(S2);
Lk = struct('ids', {cellstr(ids([2:12, 1]))});
G1 = psd_groups(S1, read_subject_table(S1), Lk);
G2 = psd_groups(S2, read_subject_table(S2), Lk);
verifyEqual(tc, {G2.kind}, {G1.kind});
verifyEqual(tc, {G2.in}, {G1.in});
verifyEqual(tc, {G2.names}, {G1.names});
end

function test_groups_of_paired_and_change_comparisons(tc)
% psd_groups: a paired comparison's two sides over the complete pairs, a
% group x change comparison's four groups (each group in each condition);
% psd_group_g: g_av for the pairs, Hedges' g of the changes, hedges_g for
% groups (as the tests' g without covariates)
S = tc.TestData.S;
subj = compose("S%02d", (1:10)');
ids = [subj + "_T0"; subj + "_T1"];
T = table(ids, [subj; subj], [repmat("T0", 10, 1); repmat("T1", 10, 1)], ...
    repmat([repmat("patient", 5, 1); repmat("control", 5, 1)], 2, 1), 'VariableNames', {'ID', 'subject', 'time', 'group'});
S.id_column = 'ID';
S.comparisons = struct('name', {'T1 - T0', 'patient - control', 'patient - control at T0'}, ...
    'A', {{'time', '==', 'T1'}, {'group', '==', 'patient'}, {'group', '==', 'patient'; 'time', '==', 'T0'}}, ...
    'B', {{'time', '==', 'T0'}, {'group', '==', 'control'}, {'group', '==', 'control'; 'time', '==', 'T0'}}, ...
    'pair_by', {'subject', 'subject', ''}, 'change', {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}, {}}, ...
    'covariates', {{}, {}, {}});
order = [3:20, 1, 2];                                % the level's recordings in another order; S01_T1 missing
Lk = struct('ids', {cellstr(ids(order(order ~= 11)))});
Gr = psd_groups(S, T, Lk);
verifyEqual(tc, {Gr.kind}, {'paired', 'change', 'groups'});
verifyEqual(tc, sum(Gr(1).in, 1), [9, 9]);           % S01 has no T1: not a pair
verifyEqual(tc, sum(Gr(2).in, 1), [4, 4, 5, 5]);
verifyEqual(tc, Gr(2).names, ["patient, T1", "patient, T0", "control, T1", "control, T0"]);
rs = RandStream('mrg32k3a', 'Seed', 4);
y = randn(rs, numel(Lk.ids), 1);
id = string(Lk.ids);
a = arrayfun(@(x) y(id == x + "_T1"), subj(2:10));
b = arrayfun(@(x) y(id == x + "_T0"), subj(2:10));
J = exp(gammaln(8 / 2) - log(sqrt(8 / 2)) - gammaln(7 / 2));
verifyEqual(tc, psd_group_g(Gr(1), y), J * mean(a - b) / sqrt((var(a) + var(b)) / 2), 'AbsTol', 1e-12);
R = perm_paired_maxT(a, b, [], struct('n_perm', 99, 'seed', 1, 'n_boot', 0));
verifyEqual(tc, psd_group_g(Gr(1), y), R.g, 'AbsTol', 1e-12);
d = a - b;
verifyEqual(tc, psd_group_g(Gr(2), y), hedges_g(d(1:4), d(5:9)), 'AbsTol', 1e-12);
verifyEqual(tc, psd_group_g(Gr(3), y), hedges_g(y(Gr(3).in(:, 1)), y(Gr(3).in(:, 2))), 'AbsTol', 1e-12);
verifyEqual(tc, psd_group_g(Gr(1), [y, 2 * y]), [1, 1] * psd_group_g(Gr(1), y), 'AbsTol', 1e-12);
end

function test_figures_take_the_recordings_of_the_tests(tc)
% psd_groups, psd_partial_values: only the recordings the tests use (a
% group of S.groups, as psd_statistics' in_groups), so a figure never shows
% a recording the tests left out; the two sides' names without a trailing
% note in brackets, else from single conditions 'column == value';
% psd_group_g without pairs in a column: NaN, no error (gammaln)
S = tc.TestData.S;
rs = RandStream('mrg32k3a', 'Seed', 12);
ids = compose("S%02d", (1:15)');
grp = [repmat("HC", 6, 1); repmat("SZ", 6, 1); repmat("BP", 3, 1)];
T = table(ids, grp, [repmat("T0", 9, 1); repmat("T1", 6, 1)], 20 + 40 * rand(rs, 15, 1), randn(rs, 15, 1), ...
    'VariableNames', {'ID', 'group', 'time', 'age', 'score'});
S.id_column = 'ID';  S.group_column = 'group';  S.groups = {'hc', 'SZ '};   % compared without case and spaces
S.comparisons = struct('name', {'SZ - HC (all)', 'Baseline', 'T1 - T0'}, ...
    'A', {{'group', '==', 'SZ'}, {'group', '==', 'SZ'}, {'time', '==', 'T1'}}, ...
    'B', {{'group', '==', 'HC'}, {'group', '==', 'HC'}, {'time', '==', 'T0'}}, ...
    'pair_by', '', 'change', {{}}, 'covariates', {{}});
Lk = struct('ids', {cellstr(ids)});
[Gr, keep] = psd_groups(S, T, Lk);
verifyEqual(tc, keep, grp ~= "BP");
verifyEqual(tc, Gr(1).sides, ["SZ", "HC"]);                    % the note in brackets left out
verifyEqual(tc, Gr(2).sides, ["SZ", "HC"]);                    % from cmp.A and cmp.B
verifyFalse(tc, any(Gr(3).in(grp == "BP", :), 'all'));         % T1 holds BP recordings too: left out
verifyEqual(tc, sum(Gr(3).in, 1), [3, 9]);
S.comparisons = S.comparisons([]);
[G0, k0] = psd_groups(S, T, Lk);                               % no comparisons: the recordings of the tests
verifyEqual(tc, G0.in, k0);
S.correlations = struct('name', 'Scores', 'columns', '^score$', 'subjects', {{}}, 'covariates', {{'age'}}, ...
    'zero_as_missing', false);
y = 0.5 * T.score + 0.02 * T.age + 0.3 * randn(rs, 15, 1);
[x, yy, adj] = psd_partial_values(S, T, ids, "score", y, "Scores", "age");
in = ~isnan(x) & ~isnan(yy);
verifyEqual(tc, in, grp ~= "BP");                              % BP: not in the tests, not drawn
verifyEqual(tc, corr(x(in), yy(in)), partialcorr(T.score(in), y(in), T.age(in)), 'AbsTol', 1e-12);
verifyEqual(tc, [mean(x(in)), mean(yy(in))], [mean(T.score(in)), mean(y(in))], 'AbsTol', 1e-12);   % units kept
verifyEqual(tc, adj, ' (adjusted for age)');
P = struct('kind', 'paired', 'pairs', [1 2; 3 4; 5 6], 'in', false(6, 2), 'isA', false(0, 1));
Y = [randn(rs, 6, 1), nan(6, 1), [1; 2; NaN; NaN; NaN; NaN]];   % all, no pair, one pair
g = psd_group_g(P, Y);
verifyTrue(tc, isfinite(g(1)) && all(isnan(g(2:3))));
end

function test_figures_of_paired_and_change_designs(tc)
% psd_figures on made-up values of a paired and a group x change comparison
% (each subject's change per group, g_av and the g of the changes, the
% covariates named from StatisticalTest, a cluster figure each), with a
% subject of another group (left out); no error and the files written
S = tc.TestData.S;
rs = RandStream('mrg32k3a', 'Seed', 13);
d = tempname;  mkdir(d);
cw = onCleanup(@() rmdir(d, 's'));
ns = 12;
subj = [compose("s%02d", (1:ns)'); "x01"];
arm = [repmat(["active"; "sham"], ns / 2, 1); "other"];
ids = [subj + "_T0"; subj + "_T1"];
T = table(ids, [subj; subj], [repmat("T0", ns + 1, 1); repmat("T1", ns + 1, 1)], [arm; arm], ...
    20 + 40 * rand(rs, 2 * ns + 2, 1), 'VariableNames', {'ID', 'subject', 'time', 'arm', 'age'});
S.subs_info = fullfile(d, 'subjects.csv');
writetable(T, S.subs_info);
S.data = fullfile(d, 'none');  S.id_column = 'ID';  S.group_column = 'arm';  S.groups = {'sham', 'active'};
S.covariates = {'age'};  S.figures_within_family = false;
S.comparisons = struct('name', {'active: T1 - T0', 'active - sham (change T1 - T0)'}, ...
    'A', {{'time', '==', 'T1'; 'arm', '==', 'active'}, {'arm', '==', 'active'}}, ...
    'B', {{'time', '==', 'T0'; 'arm', '==', 'active'}, {'arm', '==', 'sham'}}, 'pair_by', 'subject', ...
    'change', {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, 'covariates', {{}});
S.psd.bands = struct('name', {'theta', 'alpha'}, 'fmin', {4, 7}, 'fmax', {7, 13});
S.psd.measures = {'absolute', 'aperiodic'};
units = {'Fp1', 'Fp2', 'F3', 'F4', 'C3', 'C4', 'P3', 'P4', 'O1', 'O2'};
n = numel(ids);  K = numel(units);  f = 1:0.5:30;
pow = exp(randn(rs, n, K, 1) * 0.2) .* reshape(1 ./ f, 1, 1, []);
M = struct('absolute', randn(rs, n, K, 2), 'exponent', 1 + 0.1 * randn(rs, n, K), ...
    'offset', randn(rs, n, K), 'edges', repmat(reshape([4 7; 7 13], 1, 2, 2), n, 1, 1));
Lk = struct('name', 'sensor', 'level', 'sensor', 'inverse', '', 'units', {units}, 'ids', ids, 'freq', f, ...
    'pow', pow, 'flat', log10(pow) + 1, 'M', M); %#ok<NASGU> (used by evalc)
G = table();
tests = ["paired t, sign flips", ...
    "change (time == T1) - (time == T0), ANCOVA (age), Welch-type G, Freedman-Lane sign flips"];
for c = 1:2
    X = table(repmat(string(S.comparisons(c).name), K, 1), repmat(tests(c), K, 1), (1:K)', randn(rs, K, 1), ...
        (1:K)' <= 2, [1; 1; 1; zeros(K - 3, 1)], [true(3, 1); false(K - 3, 1)], rand(rs, K, 1), ...
        [0.01; 0.01; 0.01; nan(K - 3, 1)], 'VariableNames', {'Comparison', 'StatisticalTest', 'state', 'g', ...
        'significant', 'cluster', 'cluster_significant', 'p_maxT_family', 'cluster_p'});
    G = [G; X]; %#ok<AGROW>
end
res = struct('family', 'psd_sensor_absolute_alpha', 'level', 'sensor', 'measure', 'absolute', 'band', 'alpha', ...
    'dir', d, 'G', G, 'C', table());
Cl = table(repmat("psd_sensor_absolute_alpha", 2, 1), ["sensor"; "sensor"], ["absolute"; "absolute"], ...
    ["alpha"; "alpha"], ["comparison"; "comparison"], string({S.comparisons.name})', ["", ""]', [1; 1], [1; 1], ...
    [3; 3], [9; 9], [0.01; 0.01], [0.5; 0.4], ["Fp1; Fp2; F3"; "Fp1; Fp2; F3"], [0.02; 0.02], [0.02; 0.02], ...
    [true; true], ["g"; "g"], 'VariableNames', {'family', 'level', 'measure', 'band', 'kind', 'test', 'scale', ...
    'cluster', 'sign', 'size', 'mass', 'cluster_p', 'mean_effect', 'units', 'cluster_q', 'cluster_p_bb', ...
    'cluster_significant', 'mean_effect_is'});
stats = struct('res', res, 'families', table(), 'summary', table(), 'clusters', Cl); %#ok<NASGU> (used by evalc)
fig_dir = fullfile(d, 'figures');
evalc('psd_figures(S, Lk, stats, fig_dir)');
for fn = {'spectra_sensor_active_T1_T0.png', 'boxplots_sensor_absolute_active_T1_T0.png', ...
        'boxplots_sensor_absolute_active_sham_change_T1_T0_.png', ...
        'boxplots_sensor_aperiodic_alpha_active_sham_change_T1_T0_.png', 'map_sensor_absolute_active_T1_T0.png', ...
        'map_sensor_absolute_active_sham_change_T1_T0_.png', 'cluster_sensor_1.png', 'cluster_sensor_2.png'}
    verifyTrue(tc, isfile(fullfile(fig_dir, fn{1})), fn{1});
end
end

function test_cluster_test_equals_fieldtrip(tc)
% cluster_perm_test against FieldTrip's clusterstat (what
% ft_statistics_montecarlo calls with correctm 'cluster'), given the same
% statistics of the data and of every permutation
ft = fileparts(which('ft_defaults'));
assumeNotEmpty(tc, ft, 'FieldTrip not on the path');
tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
for f = {'clusterstat.m', 'findcluster.m', 'combineClusters.m'}
    copyfile(fullfile(ft, 'private', f{1}), tmp);
end
tc.applyFixture(matlab.unittest.fixtures.PathFixture(tmp));
rs = RandStream('mrg32k3a', 'Seed', 3);
K = 40;  n_perm = 3000;
xy = rand(rs, K, 2);
A = squareform(pdist(xy)) < 0.3;  A(1:K + 1:end) = false;
df = 30 + randi(rs, 10, 1, K);                        % a df per column, as with missing values
T = tinv(rand(rs, n_perm, K), 30);  T(:, 3) = NaN;   % a column not tested
for rep = 1:3
    t_obs = tinv(rand(rs, 1, K), 30);
    t_obs(1:10) = t_obs(1:10) + (rep - 1.5) * 3;      % a planted cluster: none, negative, positive
    t_obs(3) = NaN;
    t_obs(20:23) = t_obs(20:23) - 2.5;                % and a negative one
    C = cluster_perm_test(t_obs, T, df, A, 0.05);
    cfg = struct('dim', [K 1], 'numrandomization', n_perm, 'feedback', 'no', 'tail', 0, ...
        'clustertail', 0, 'clusterstatistic', 'maxsum', 'clusterthreshold', 'parametric', ...
        'connectivity', A, 'clustercritval', [tinv(0.025, df(:)), tinv(0.975, df(:))]);
    [~, st] = evalc('clusterstat(cfg, T'', t_obs'')');
    for s = [1 -1]
        if s > 0, f = 'pos'; else, f = 'neg'; end
        mine = C(C.cluster_sign == s, :);
        if ~isfield(st, [f 'clusters']) || isempty(st.([f 'clusters']))
            verifyEmpty(tc, mine, sprintf('rep %d: FieldTrip found no %s cluster', rep, f));
            continue
        end
        lab = st.([f 'clusterslabelmat'])(:)';
        verifyEqual(tc, C.cluster_sign(lab > 0)', repmat(s, 1, nnz(lab > 0)), ...
            sprintf('rep %d: the %s supra-threshold columns', rep, f));
        verifyEqual(tc, nnz(C.cluster_sign == s), nnz(lab > 0));
        cl = st.([f 'clusters']);
        for j = 1:numel(cl)
            in = lab == j;
            verifyEqual(tc, numel(unique(C.cluster(in))), 1, 'one FieldTrip cluster is one cluster here');
            verifyEqual(tc, C.cluster_size(find(in, 1)), nnz(in));
            verifyEqual(tc, C.cluster_mass(find(in, 1)), cl(j).clusterstat, 'RelTol', 1e-10);
            verifyEqual(tc, C.cluster_p(find(in, 1)), min(1, 2 * cl(j).prob), 'AbsTol', 1e-12, ...
                'p = FieldTrip''s, doubled (correcttail ''prob'')');
        end
    end
end
end

function test_neighbours(tc)
S = tc.TestData.S;
ch = {'Fz', 'FCz', 'Cz', 'CPz', 'Pz', 'C1', 'C2', 'C3', 'C4', 'O1', 'Oz', 'O2', 'Fp1', 'Fp2'};
[A, info] = psd_adjacency('sensor', ch, S);
verifyEqual(tc, A, A');
verifyFalse(tc, any(diag(A)));
c = @(x) strcmp(ch, x);
verifyTrue(tc, all(A(c('Cz'), c('C1') | c('C2') | c('FCz') | c('CPz'))));
verifyFalse(tc, A(c('Fp1'), c('Oz')));
verifyEqual(tc, info.n_neighbours, sum(A, 2));
L = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat'));
labels = {L.Scouts.Label};
[B, info] = psd_adjacency('source', labels, S);
r = @(x) strcmp(labels, x);
verifyTrue(tc, B(r('precentral L'), r('postcentral L')));
verifyTrue(tc, B(r('lateraloccipital R'), r('inferiorparietal R')));
verifyFalse(tc, B(r('precentral L'), r('precentral R')));         % never across the hemispheres
verifyFalse(tc, B(r('frontalpole L'), r('lateraloccipital L')));
verifyEqual(tc, info.hemi(r('cuneus L')), 1);
verifyEqual(tc, info.hemi(r('cuneus R')), 2);
verifyTrue(tc, all(info.n_neighbours >= 1));
% Brainstorm's vertex adjacency (VertConn) and the triangles' edges give the same region pairs
[Sc, C] = get_atlas(S.atlases{1}, [], {'Faces', 'VertConn'});
verifyNotEmpty(tc, C.VertConn, 'the shipped cortex has its VertConn');
region = zeros(size(C.VertConn, 1), 1);
for k = 1:numel(Sc), region(Sc(k).Vertices) = k; end
[vi, vj] = find(C.VertConn);
R = region(C.Faces);
pf = [R(:, [1 2]); R(:, [2 3]); R(:, [1 3])];
pv = [region(vi), region(vj)];
keep = @(q) unique(sort(q(all(q > 0, 2) & q(:, 1) ~= q(:, 2), :), 2), 'rows');
verifyEqual(tc, keep(pv), keep(pf));
end

function test_source_signals_as_stage1(tc)
% the regions' signals of the PSD step are those stage 1 saves
S = tc.TestData.S;
S.data = static_test_recordings(S);
S.file_pattern = {'sub-*/eeg/*_eeg.set'};
S.results = fullfile(tempdir, 'psd_test_stage1');
S.save_scouts = true;
c = onCleanup(@() rmdir_if(S.results));
subs = get_subs(S.data, S.file_pattern);
sub = subs{1};
out = fullfile(S.results, 'Connectivity');
mkdir(out);
evalc('qc = run_pipeline(sub, S.data, out, S);');
verifyEqual(tc, qc.status, "ok", qc.message);
[~, stem] = fileparts(sub);
w = load(fullfile(out, 'Scouts time-series', stem, 'Scouts_eloreta_ASA_10-05_343_Desikan_Killiany_68.mat'));
eeg = get_eeg_data(fullfile(S.data, sub), S);
ftElec = get_ftElec(S.montages{1});
[X, labels, idx] = get_eeg_montage(eeg.data, eeg.label, ftElec.label, S.channel_subset);
verifyEqual(tc, labels(:), w.channels(:));
X = X - mean(X, 1);
[src, roi] = psd_source_signals(X, idx, eeg.srate, sub, S);
verifyEqual(tc, roi(:), w.roi_labels(:));
verifyEqual(tc, double(src{1}), double(w.src_data), 'AbsTol', 1e-9 * max(abs(double(w.src_data(:)))));
end

function test_point_spread(tc)
% psd_point_spread on a resolution matrix set by hand (R = Wr * Ln exactly,
% through a leadfield of full column rank whose products are exact, so the
% tie below is exact on every platform): each value worked out on paper,
% ties sharing the best rank, cancellation, a region without sources,
% operators that are not numbers
R = [0.5 1 0.5 0.3 0 0
     0   2 0   1  0.1 -1
     0.1 0 0   0  0   0];
vert = {[1 2 3], [4 5 6], []};
pos = [0 0 0; 1 0 0; 2 0 0; 0 5 0; 0 6 0; 0 9 0];    % centres: sources 2 and 5
Ln = [eye(6); zeros(2, 6)];                           % 8 channels x 6 sources
Wr = [R, zeros(3, 2)];
verifyEqual(tc, Wr * Ln, R);
P = psd_point_spread(Wr, Ln, vert, pos);
verifyEqual(tc, P.own_share, [1.5 / 1.59; 2.01 / 6.01; NaN], 'AbsTol', 1e-12);
verifyEqual(tc, P.rank_focal, [2; 1; NaN]);           % source 2 shows most in region 2
verifyEqual(tc, P.rank_whole, [1; 2; NaN]);           % region 1: a tie with region 2 (4 and 4)
verifyEqual(tc, P.kept_whole, [1; 0.1 / 2.1; NaN], 'AbsTol', 1e-12);
verifyEqual(tc, P.n_sources, [3; 3; 0]);
Wn = Wr;  Wn(3, :) = NaN;                             % region 3 with a source, its operator NaN
Pn = psd_point_spread(Wn, Ln, {[1 2 3], [4 5 6], 6}, pos);
verifyEqual(tc, [Pn.own_share(3), Pn.rank_focal(3), Pn.rank_whole(3), Pn.kept_whole(3)], nan(1, 4));
verifyEqual(tc, [Pn.rank_focal(1:2), Pn.rank_whole(1:2)], [2 1; 1 2]);   % the others unchanged
verifyError(tc, @() psd_point_spread(Wr(1:2, :), Ln, vert, pos), 'psd_point_spread:size');
verifyError(tc, @() psd_point_spread(Wr, Ln(1:7, :), vert, pos), 'psd_point_spread:size');
end

function test_point_spread_of_the_regions(tc)
% psd_source_signals' point spread on the template head (eLORETA with the
% sign-flipped mean, LCMV with 'pca', eLORETA with free orientation and
% 'pca'): one source at the central source of each region, each with its
% own cosine, through psd_source_signals itself: at each cosine's
% frequency, the rank of the region's own signal power is rank_focal; the
% other values from the regions' operators and the leadfield along the
% normals (unit length on the template: no warning)
S = tc.TestData.S;
S.montages = {'EEGLAB_61'};  S.atlases = {'Desikan_Killiany_68'};
[~, lf] = get_ftHeadmodel_and_ftLeadfield('EEGLAB_61', 'Desikan_Killiany_68', S);
Cx = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'tess_cortex_pial_low.mat'), 'VertNormals', 'Vertices');
verifyEqual(tc, vecnorm(Cx.VertNormals, 2, 2), ones(size(Cx.Vertices, 1), 1), 'AbsTol', 1e-6);
A = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat'));
vert = arrayfun(@(sc) sc.Vertices(:)', A.Scouts(:)', 'UniformOutput', false);
K = numel(vert);
Ln = zeros(61, numel(lf.leadfield));
for i = 1:numel(lf.leadfield)
    g = lf.leadfield{i} - mean(lf.leadfield{i}, 1);
    Ln(:, i) = g * Cx.VertNormals(i, :)';
end
c = zeros(1, K);
for k = 1:K
    d = sum((Cx.Vertices(vert{k}, :) - mean(Cx.Vertices(vert{k}, :), 1)) .^ 2, 2);
    [~, j] = min(d);  c(k) = vert{k}(j);
end
T = 2000;  fs = 250;
Sg = cos(2 * pi * (1:K)' * (0:T - 1) / T);             % K orthogonal cosines
X = Ln(:, c) * Sg;
Xc = X - mean(X, 2);
Cov = Xc * Xc' / T;                                    % as psd_source_signals (for 'pca')
setups = {'eloreta', 'normal', 'mean'; 'lcmv', 'normal', 'pca'; 'eloreta', 'free', 'pca'};
for q = 1:size(setups, 1)
    S.inv = setups(q, 1);  S.orientation = setups{q, 2};  S.scout_function = setups{q, 3};
    name = strjoin(setups(q, :), ', ');
    if q == 1
        [src, ~, ~, filt, vert2, spread] = verifyWarningFree(tc, @() psd_source_signals(X, 1:61, fs, 'sim.set', S));
    else
        [src, ~, ~, filt, vert2, spread] = psd_source_signals(X, 1:61, fs, 'sim.set', S);
    end
    verifyEqual(tc, vert2, vert);
    amp = double(src{1}) * Sg' / (T / 2);              % regions x sources: R(:, c)
    rank_sim = arrayfun(@(k) 1 + nnz(amp(:, k) .^ 2 > amp(k, k) ^ 2), 1:K)';
    P = spread{1};
    verifyEqual(tc, P.rank_focal, rank_sim, name);
    op = get_scouts_timeseries(filt{1}, 'Desikan_Killiany_68', Cov, S.scout_function);
    R = op * Ln;
    verifyEqual(tc, amp, R(:, c), 'AbsTol', 1e-9 * max(abs(amp(:))), name);
    for k = 1:K
        own = R(k, vert{k});
        verifyEqual(tc, P.own_share(k), sum(own .^ 2) / sum(R(k, :) .^ 2), 'RelTol', 1e-9, name);
        verifyEqual(tc, P.kept_whole(k), abs(sum(own)) / sum(abs(own)), 'RelTol', 1e-9, name);
        w = sum(R(:, vert{k}), 2) .^ 2;
        verifyEqual(tc, P.rank_whole(k), 1 + nnz(w > w(k)), name);
    end
    verifyEqual(tc, P.n_sources, cellfun(@numel, vert(:)));
    verifyTrue(tc, all(P.own_share > 0 & P.own_share < 1 & P.kept_whole >= 0 & P.kept_whole <= 1), name);
end
S.inv = {'eloreta'};  S.orientation = 'normal';
S.scout_function = 'max';                              % not linear: no values
[~, ~, ~, ~, ~, spread] = psd_source_signals(X, 1:61, fs, 'sim.set', S);
verifyEmpty(tc, spread{1});
end

function test_normals_not_of_unit_length(tc)
% a head whose cortex normals are not of unit length (the shipped ICBM152's
% files in a head folder, each normal of a random length from 0.5 to 2):
% psd_source_signals warns and normalises them, as stage 1 does, and
% get_scouts_timeseries takes them as directions in the regions' sign flip,
% so the region signals and their point spread equal the shipped head's
S = tc.TestData.S;
S.montages = {'ASA_10-05_343'};  S.atlases = {'Desikan_Killiany_68'};  S.inv = {'eloreta'};
S.orientation = 'normal';  S.scout_function = 'mean';
in = fullfile(S.root, '1- EEG source connectivity', 'inputs');
top = tempname;
folder = fullfile(top, 'scaled');
mkdir(folder);
c = onCleanup(@() rmdir(top, 's'));
for f = {'tess_head', 'tess_outerskull', 'tess_innerskull'}
    copyfile(fullfile(in, [f{1} '.mat']), folder);
end
cx = load(fullfile(in, 'tess_cortex_pial_low.mat'));
cx.VertNormals = cx.VertNormals .* (0.5 + 1.5 * rand(RandStream('mrg32k3a', 'Seed', 3), size(cx.VertNormals, 1), 1));
save(fullfile(folder, 'tess_cortex.mat'), '-struct', 'cx');
copyfile(fullfile(in, 'channel_ASA_10-05_343_bs.mat'), fullfile(folder, 'channel_ASA_10-05_343.mat'));
lf = fullfile(folder, 'ftLeadfield_ASA_10-05_343_normal.mat');
copyfile(fullfile(in, 'ftLeadfield_ASA_10-05_343_normal.mat'), lf);
anatomy_key = file_fingerprint(fullfile(folder, {'tess_head.mat', 'tess_outerskull.mat', 'tess_innerskull.mat', ...
    'tess_cortex.mat', 'channel_ASA_10-05_343.mat'}));   % as get_ftHeadmodel_and_ftLeadfield keeps it
save(lf, 'anatomy_key', '-append');
idx = 1:5:343;
X = randn(RandStream('mrg32k3a', 'Seed', 5), numel(idx), 2000);
X = X - mean(X, 1);                                    % average-referenced, as psd_recording reads it
[src0, lab0, ~, ~, ~, sp0] = verifyWarningFree(tc, @() psd_source_signals(X, idx, 250, 'sim.set', S));
S.anatomy = folder;
[src1, lab1, A1, ~, ~, sp1] = verifyWarning(tc, @() psd_source_signals(X, idx, 250, 'sim.set', S), 'psd:normals');
verifyEqual(tc, A1.name, 'scaled');
[ok, j] = ismember(string(lab0), string(lab1));
verifyTrue(tc, all(ok));
a = double(src0{1});  b = double(src1{1});
verifyEqual(tc, b(j, :), a, 'AbsTol', 1e-9 * max(abs(a(:))));
for f = ["own_share", "rank_focal", "rank_whole", "kept_whole", "n_sources"]
    verifyEqual(tc, sp1{1}.(f)(j), sp0{1}.(f), 'AbsTol', 1e-9, f);
end
end

function test_settings(tc)
S = tc.TestData.S;
verifyEqual(tc, {S.psd.bands.name}, {'delta', 'theta', 'alpha', 'alpha1', 'alpha2', 'beta', 'beta1', 'beta2'});
verifyEqual(tc, [S.psd.bands.fmin; S.psd.bands.fmax], [1 4 7 7 10 13 13 20; 4 7 13 10 13 30 20 30]);
verifyEqual(tc, S.psd.total, [1 30]);
verifyTrue(tc, S.psd.run && S.psd.cluster.run);
verifyEmpty(tc, S.psd.n_perm);                            % [] = S.n_perm
verifyEqual(tc, S.psd.region_spectra, 'signal');
verifyTrue(tc, S.psd.vertex_maps);
verifyEqual(tc, S.psd.channel_share, 1);
S2 = S;  S2.psd = struct('segment', 2);                   % partial: the rest from the defaults
lastwarn('');  S2 = check_settings(S2);  [~, id] = lastwarn();   % 1 Hz = 2 bins of 0.5 Hz: no warning
verifyNotEqual(tc, id, 'check_settings:psd_low_frequency');
S3 = S;  S3.psd.freq_range = [0.25 45];  S3.psd.total = [1 30];
verifyWarning(tc, @() check_settings(S3), 'check_settings:psd_low_frequency');
verifyEqual(tc, S2.psd.segment, 2);
verifyEqual(tc, S2.psd.fit_range, [2 40]);
S2 = S;  S2.psd = struct('bands', struct('name', 'alpha_iaf', 'fmin', 'iaf-bins', 'fmax', 'iaf+bins'));
S2 = check_settings(S2);
verifyEqual(tc, S2.psd.bands.name, 'alpha_iaf');
verifyEqual(tc, S.psd.power_line, '50');
S2 = S;  S2.psd = struct('power_line', 60);
verifyEqual(tc, getfield(check_settings(S2), 'psd', 'power_line'), '60'); %#ok<GFLD>
S2 = S;  S2.psd = struct('bands', struct('name', 'gamma', 'fmin', 30, 'fmax', 45));   % relative: not a share
verifyWarning(tc, @() check_settings(S2), 'check_settings:psd_total');
verifyWarning(tc, @() check_settings(S2), 'check_settings:periodic_range');   % periodic: only up to 40 Hz (fit)
S2.psd.measures = {'absolute'};
verifyWarningFree(tc, @() check_settings(S2));
bad = {struct('measure', {{'absolute'}}), struct('measures', {{'abs'}}), struct('levels', {{'scalp'}}), ...
    struct('fit_range', [2 60]), struct('total', [0.5 30]), struct('overlap', 1), ...
    struct('bands', struct('name', 'gamma', 'fmin', 30, 'fmax', 60)), ...
    struct('bands', struct('name', {'a', 'a'}, 'fmin', {1, 2}, 'fmax', {2, 3})), ...
    struct('cluster', struct('run', true, 'alpha', 2)), struct('run', 'yes'), struct('n_perm', 0), struct('n_perm', 2.5), ...
    struct('region_spectra', 'mean'), struct('region_spectra', 1), struct('vertex_maps', 'yes'), ...
    struct('vertex_maps', [true false]), struct('power_line', '55'), struct('power_line', true), ...
    struct('channel_share', 0), struct('channel_share', 1.1), struct('channel_share', 'all')};
for i = 1:numel(bad)
    S2 = S;  S2.psd = bad{i};
    verifyError(tc, @() check_settings(S2), 'check_settings:psd', jsonencode(bad{i}));
end
end

function test_channel_share(tc)
% S.psd.channel_share: two of the 16 recordings each lack a channel (O1,
% Fp1). With 1 (default) both are left out; with 0.9 both are kept, NaN in
% the recording that lacks them, tested on the 15 others, and left out of
% the cluster test, whose channels (those of every recording), neighbours
% and clusters stay those of 1, as do the other channels' tests (Fp1 is
% the first channel: the recordings keep their order in the tests)
S = tc.TestData.S;
folder0 = alpha_dataset(S);
folder = fullfile(tempdir, 'psd_test_recordings_share');
rmdir_if(folder);
copyfile(folder0, folder);
c0 = onCleanup(@() rmdir_if(folder));
drop = {'sub-control01', 'O1'; 'sub-patient01', 'Fp1'};
for i = 1:size(drop, 1)
    f = fullfile(folder, drop{i, 1}, 'eeg', [drop{i, 1} '_task-rest_eeg.set']);
    w = load(f, '-mat');
    EEG = w.EEG;
    keep = ~strcmpi({EEG.chanlocs.labels}, drop{i, 2});
    verifyEqual(tc, nnz(~keep), 1);
    EEG.data = EEG.data(keep, :);  EEG.chanlocs = EEG.chanlocs(keep);  EEG.nbchan = nnz(keep);
    save(f, 'EEG', '-v7');
end
S.data = folder;
S.file_pattern = {'sub-*/eeg/*_eeg.set'};
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(folder, 'participants.tsv');
S.id_column = 'participant_id';
S.results = fullfile(tempdir, 'psd_test_results_share');
rmdir_if(S.results);
c1 = onCleanup(@() rmdir_if(S.results));
S.n_perm = 500;  S.figures = false;
S.psd.levels = {'sensor'};
S.psd.measures = {'absolute'};
S.psd.bands = struct('name', 'alpha', 'fmin', 7, 'fmax', 13);
S.correlations = struct('name', 'Score', 'columns', '^score$', 'subjects', {{'group', '==', 'patient'}}, ...
    'covariates', {{}}, 'zero_as_missing', false);
S.run_name = 'all';
log1 = evalc('run_psd_analysis(S);');
verifySubstring(tc, regexprep(log1, '\s+', ' '), 'Channels left out of the PSD maps and tests (not in every recording');
S2 = S;  S2.run_name = 'share';  S2.psd.channel_share = 0.9;
log2 = evalc('run_psd_analysis(S2);');
verifySubstring(tc, regexprep(log2, '\s+', ' '), 'Channels kept in the PSD maps and tests although some recordings lack them');
verifyFalse(tc, contains(log2, 'Channels left out'));
w1 = load(fullfile(S.results, 'PSD', 'all', 'psd_values.mat'), 'psd');
w2 = load(fullfile(S.results, 'PSD', 'share', 'psd_values.mat'), 'psd');
u1 = string(w1.psd(1).units);  u2 = string(w2.psd(1).units);
verifyEqual(tc, numel(u1), 62);
verifyEqual(tc, numel(u2), 64);
verifyEqual(tc, u2(ismember(u2, u1)), u1);                 % the cap's order
verifyTrue(tc, all(w1.psd(1).present(:)));
P2 = w2.psd(1).present;
for i = 1:size(drop, 1)
    r = strcmp(w2.psd(1).stems, [drop{i, 1} '_task-rest_eeg']);
    c = u2 == drop{i, 2};
    verifyEqual(tc, find(~P2(:, c)), find(r));
    verifyTrue(tc, isnan(w2.psd(1).M.absolute(r, c)));
    verifyTrue(tc, all(~isnan(w2.psd(1).M.absolute(~r, c))));
end
verifyEqual(tc, nnz(~P2), 2);
[~, j] = ismember(u1, u2);
verifyEqual(tc, w2.psd(1).M.absolute(:, j), w1.psd(1).M.absolute, 'AbsTol', 1e-12);   % the same values
sa1 = fullfile(S.results, 'PSD', 'all', 'Statistical analysis');
sa2 = fullfile(S.results, 'PSD', 'share', 'Statistical analysis');
verifyEqual(tc, readtable(fullfile(sa2, 'neighbours_sensor.csv'), 'TextType', 'string'), ...
    readtable(fullfile(sa1, 'neighbours_sensor.csv'), 'TextType', 'string'));   % the 62 of every recording
for kind = ["group_comparison", "correlations"]
    G1 = readtable(fullfile(sa1, 'sensor', "psd_sensor_absolute_alpha_" + kind + ".csv"), 'TextType', 'string');
    G2 = readtable(fullfile(sa2, 'sensor', "psd_sensor_absolute_alpha_" + kind + ".csv"), 'TextType', 'string');
    verifyEqual(tc, height(G2), height(G1) / 62 * 64);
    [in, j] = ismember(G2.Unit, G1.Unit);
    verifyEqual(tc, sort(unique(G2.Unit(~in))), ["Fp1"; "O1"]);
    G1 = G1(j(in), :);  G2o = G2(~in, :);  G2 = G2(in, :);
    for v = intersect(["t", "p_unc", "g", "r", "N_A", "N_B", "N", "cluster", "cluster_sign", "cluster_mass", ...
            "cluster_p"], string(G1.Properties.VariableNames))
        verifyEqual(tc, G2.(v), G1.(v), 'AbsTol', 1e-9, kind + ": " + v);
    end
    verifyEqual(tc, G2o.cluster, zeros(height(G2o), 1));      % out of the clusters
    verifyTrue(tc, all(isnan(G2o.cluster_p)));
    if kind == "group_comparison"
        verifyEqual(tc, G2o.N_A + G2o.N_B, repmat(15, height(G2o), 1));   % tested on the recordings with it
        verifyTrue(tc, all(~isnan(G2o.p_unc)));
    end
end
end

function test_planted_alpha_difference(tc)
S = tc.TestData.S;
[folder, truth] = alpha_dataset(S);
S.data = folder;
S.file_pattern = {'sub-*/eeg/*_eeg.set'};
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(folder, 'participants.tsv');
S.id_column = 'participant_id';
S.results = fullfile(tempdir, 'psd_test_results');
S.run_name = 'test';
S.n_perm = 1000;
S.figures = true;
S.psd.bands = struct('name', {'alpha', 'beta2'}, 'fmin', {7, 20}, 'fmax', {13, 30});   % planted, and not
S.correlations = struct('name', 'Score', 'columns', '^score$', 'subjects', {{'group', '==', 'patient'}}, ...
    'covariates', {{}}, 'zero_as_missing', false);
out = fullfile(S.results, 'PSD', 'test');
c = onCleanup(@() rmdir_if(out));
log = evalc('run_psd_analysis(S);');
verifyFalse(tc, contains(log, 'failed'), log);
Q = readtable(fullfile(out, 'recordings.csv'), 'TextType', 'string');
verifyEqual(tc, height(Q), 16);
verifyEqual(tc, Q.status, repmat("ok", 16, 1));
verifyGreaterThan(tc, min(Q.fit_r2_sensor), 0.9);
verifyTrue(tc, all(Q.used_share > 0.5 & Q.used_share <= 1 + 1e-12));   % inside the Welch segments
verifyEqual(tc, Q.used_s, Q.used_share .* Q.analysed_s, 'RelTol', 1e-12);
verifyTrue(tc, all(Q.fit_r2_low_sensor >= 0 & Q.fit_r2_low_sensor <= 1));
verifyTrue(tc, all(Q.peaks_at_limit_sensor >= 0 & Q.peaks_at_limit_sensor <= 1));
verifyTrue(tc, isfile(fullfile(out, 'values_sensor_n_peaks.csv')));
% the muscle index: that of the spectral profile (spectral_profile_summary) on these spectra
w = load(fullfile(out, 'psd_values.mat'), 'psd');
ks = find(strcmp({w.psd.level}, 'sensor'), 1);
Ls = w.psd(ks);
verifyTrue(tc, all(isfinite(Q.hf_temporal) & Q.hf_temporal < 0));
nc = numel(Ls.units);  nfr = numel(Ls.freq);
iaf0 = struct('value', 10, 'paf', 10, 'cog', 10, 'irasa', 10, 'specparam', 10, 'source', "paf", 'flag', "");
q0 = struct('alpha_pw', ones(nc, 1), 'alpha_cf', 10 * ones(nc, 1), 'exponent', ones(nc, 1), ...
    'offset', ones(nc, 1), 'r2', ones(nc, 1));
for i = 1:numel(Ls.stems)
    R1 = struct('labels', {Ls.units}, 'iaf', iaf0, 'freq', Ls.freq, 'freq_fit', Ls.freq, ...
        'aperiodic', zeros(nc, nfr), 'pow', reshape(double(Ls.pow(i, :, :)), nc, nfr), 'fooof', q0);
    M1 = spectral_profile_summary(R1, S.iaf);
    verifyEqual(tc, Q.hf_temporal(Q.recording == Ls.stems{i}), M1.hf_temporal, 'RelTol', 1e-10);
end
verifyTrue(tc, contains(log, 'Muscle index (hf_temporal'));
nf = string(Q.near_fit_start);                              % an empty column is read as numbers
verifyTrue(tc, all(ismissing(nf) | nf == ""));               % alpha, beta2: far from 2 Hz
verifyFalse(tc, contains(regexprep(log, '\s+', ' '), 'start of the specparam fit'));
sa = fullfile(out, 'Statistical analysis');
for f = {'summary.csv', 'families.csv', 'clusters.csv', 'neighbours_sensor.csv', 'neighbours_source_eloreta.csv'}
    verifyTrue(tc, isfile(fullfile(sa, f{1})), f{1});
end
for f = {'spectra_sensor_patient_control.png', 'map_sensor_relative_patient_control.png', ...
        'map_source_eloreta_periodic_patient_control.png', 'boxplots_source_eloreta_absolute_patient_control.png', ...
        'map_sensor_aperiodic_alpha_patient_control.png'}
    verifyTrue(tc, isfile(fullfile(out, 'figures', f{1})), f{1});
end
f3 = fullfile(out, 'figures', 'map_source_eloreta_periodic_patient_control.fig');   % the 3-D cortex maps
verifyTrue(tc, isfile(f3));
verifyFalse(tc, isfile(fullfile(out, 'figures', 'map_sensor_periodic_patient_control.fig')));
fig = openfig(f3, 'new', 'invisible');
verifyEqual(tc, numel(findobj(fig, 'Type', 'axes')), 2);                  % a brain per band
verifySubstring(tc, fig.CreateFcn, 'rotate3d');                         % opens visible, to be turned
close(fig);
% S.figures_within_family (on by default): a comparison's map is drawn
% again in figures/within_family when it marks channels or regions with
% p_maxT_family <= alpha, or clusters with cluster_p (x 1 map) <= alpha,
% beyond its significant ones; the clusters significant within their
% family only get their figure there; a README.txt when it holds a figure
wf = fullfile(out, 'figures', 'within_family');
Cl = readtable(fullfile(sa, 'clusters.csv'), 'TextType', 'string');
for lev = ["sensor", "source_eloreta"]
    for m = ["absolute", "relative", "periodic"]
        extra = false;
        for b = ["alpha", "beta2"]
            X = readtable(fullfile(sa, lev, "psd_" + lev + "_" + m + "_" + b + "_group_comparison.csv"), ...
                'TextType', 'string');
            u = X.p_maxT_family <= S.alpha;
            cl = X.cluster > 0 & X.cluster_p <= S.alpha;      % (c: the onCleanup above)
            extra = extra || any(u & ~X.significant) || any(cl & ~X.cluster_significant);
        end
        verifyEqual(tc, isfile(fullfile(wf, "map_" + lev + "_" + m + "_patient_control.png")), extra, lev + " " + m);
    end
end
for i = find(Cl.kind == "comparison")'
    verifyEqual(tc, isfile(fullfile(wf, sprintf('cluster_%s_%d.png', Cl.level(i), i))), ...
        Cl.cluster_p(i) <= S.alpha && ~Cl.cluster_significant(i), sprintf('cluster %d', i));
end
verifyEqual(tc, isfile(fullfile(wf, 'README.txt')), ~isempty(dir(fullfile(wf, '*.png'))));
fams = readtable(fullfile(sa, 'summary.csv'), 'TextType', 'string');
verifyEqual(tc, height(fams), 2 * 9);                     % 2 levels x (3 measures x 2 bands + 3)
% the sensor level: posterior channels differ, more than frontal ones
G = readtable(fullfile(sa, 'sensor', 'psd_sensor_relative_alpha_group_comparison.csv'), 'TextType', 'string');
post = ismember(G.Unit, ["O1", "Oz", "O2", "PO7", "PO8"]);
front = ismember(G.Unit, ["Fp1", "Fpz", "Fp2", "AF7", "AF8"]);
verifyTrue(tc, all(G.g(post) > 0) && all(G.significant(post) | G.cluster_significant(post)));
verifyGreaterThan(tc, mean(G.g(post)) - mean(G.g(front)), 0.5);
% the regions: the occipital ones, more than the frontal ones
G = readtable(fullfile(sa, 'source_eloreta', 'psd_source_eloreta_periodic_alpha_group_comparison.csv'), 'TextType', 'string');
occ = startsWith(G.Unit, ["lateraloccipital", "cuneus", "pericalcarine", "lingual"]);
fr = startsWith(G.Unit, ["frontalpole", "rostralmiddlefrontal", "superiorfrontal", "medialorbitofrontal"]);
verifyTrue(tc, all(G.g(occ) > 0) && mean(G.significant(occ) | G.cluster_significant(occ)) >= 0.75);
verifyGreaterThan(tc, mean(G.g(occ)) - mean(G.g(fr)), 0.5);
% the score follows the patients' occipital alpha
C = readtable(fullfile(sa, 'source_eloreta', 'psd_source_eloreta_periodic_alpha_correlations.csv'), 'TextType', 'string');
verifyGreaterThan(tc, mean(C.r(startsWith(C.Unit, ["lateraloccipital", "cuneus"]))), 0.5);
% not planted: beta2 power
G = readtable(fullfile(sa, 'sensor', 'psd_sensor_absolute_beta2_group_comparison.csv'), 'TextType', 'string');
verifyFalse(tc, any(G.significant) || any(G.cluster_significant));
Cl = readtable(fullfile(sa, 'clusters.csv'), 'TextType', 'string');
verifyTrue(tc, any(Cl.cluster_significant & Cl.family == "psd_sensor_relative_alpha" & Cl.sign == 1));
verifyFalse(tc, any(Cl.cluster_significant & Cl.band == "beta2" & Cl.measure ~= "relative"));   % relative beta2
                                        % is a share of 1-30 Hz: more alpha lowers it (a true effect)
% a region cluster's members are joined by '; ' (region names hold a
% space) and read back as the regions of the tables
Rg = Cl(startsWith(Cl.level, "source"), :);
verifyNotEmpty(tc, Rg);
Gs = readtable(fullfile(sa, 'source_eloreta', 'psd_source_eloreta_periodic_alpha_group_comparison.csv'), 'TextType', 'string');
for i = 1:height(Rg)
    verifyTrue(tc, all(ismember(split(Rg.units(i), "; "), Gs.Unit)));
end
% the regions' power from their signal against the mean of their sources'
% power: never more (Cauchy-Schwarz), and the planted difference in both
R = readtable(fullfile(out, 'region_power_check.csv'), 'TextType', 'string');
verifyEqual(tc, height(R), 68 * 2);                   % regions x bands, one comparison
verifyLessThanOrEqual(tc, max(R.ratio_q3), 1 + 1e-9);
verifyGreaterThan(tc, min(R.ratio_q1), 0);
occ_r = R.band == "alpha" & startsWith(R.region, ["lateraloccipital", "cuneus", "pericalcarine", "lingual"]);
verifyTrue(tc, all(R.g_absolute_signal(occ_r) > 0) && all(R.g_absolute_vertex_mean(occ_r) > 0));
verifyTrue(tc, isfile(fullfile(out, 'figures', 'region_power_check_eloreta.png')));
% the region signals' point spread (descriptive): a row per region, values
% in their ranges
Q = readtable(fullfile(out, 'region_point_spread.csv'), 'TextType', 'string');
verifyEqual(tc, height(Q), 68);
verifyEqual(tc, unique(Q.inverse), "eloreta");
verifyTrue(tc, all(Q.own_share_q1 <= Q.own_share_median & Q.own_share_median <= Q.own_share_q3));
verifyTrue(tc, all(Q.own_share_median > 0 & Q.own_share_median < 1));
verifyTrue(tc, all(Q.kept_whole_median >= 0 & Q.kept_whole_median <= 1));
verifyTrue(tc, all(Q.rank_focal_median >= 1 & Q.rank_focal_median <= 68));
nsrc = arrayfun(@(s) numel(s.Vertices), get_atlas(S.atlases{1}, []));
verifyEqual(tc, Q.n_sources, nsrc(:));
verifyTrue(tc, isfile(fullfile(out, 'figures', 'region_point_spread_eloreta.png')));
% the sources' maps: values of every source, the largest g in the occipital
% sources, g as hedges_g, the figures
w = load(fullfile(out, 'vertex_values_eloreta.mat'));
Vk = w.Vk;
[Sc, Cx] = get_atlas(S.atlases{1}, [], {'Vertices'});
nv = size(Cx.Vertices, 1);
verifySize(tc, Vk.values.absolute, [16 nv 2]);
verifySize(tc, Vk.values.relative, [16 nv 2]);
verifyEqual(tc, numel(Vk.groups), 1);
g = double(Vk.groups.absolute.g(:, 1));                % alpha, patient - control
isocc = startsWith({Sc.Label}, {'lateraloccipital', 'cuneus', 'pericalcarine', 'lingual'});
isfr = startsWith({Sc.Label}, {'frontalpole', 'rostralmiddlefrontal', 'superiorfrontal', 'medialorbitofrontal'});
vo = [Sc(isocc).Vertices];  vf = [Sc(isfr).Vertices];
verifyGreaterThan(tc, median(g(vo)) - median(g(vf)), 0.5);
verifyGreaterThan(tc, median(g(vo)), 1);
[~, v] = max(g);
[~, row] = ismember(string(Vk.ids), truth.ids);
pat = truth.group(row) == "patient";
x = double(Vk.values.absolute(:, v, 1));
verifyEqual(tc, g(v), hedges_g(x(pat), x(~pat)), 'RelTol', 1e-5);
verifyEqual(tc, numel(Vk.correlations), 1);
for f = {'vertex_absolute_eloreta_patient_control.png', 'vertex_relative_eloreta_patient_control.png', ...
        'vertex_absolute_eloreta_patient_control.fig', 'vertex_absolute_eloreta_r_Score_score.png'}
    verifyTrue(tc, isfile(fullfile(out, 'figures', f{1})), f{1});
end
% S.psd.region_spectra = 'vertex_mean': the regions' statistics on the mean
% of their sources' power, from the same kept spectra
S2 = S;
S2.run_name = 'test_vm';
S2.figures = false;
S2.correlations = S2.correlations([]);
S2.psd.region_spectra = 'vertex_mean';
out2 = fullfile(S.results, 'PSD', 'test_vm');
c3 = onCleanup(@() rmdir_if(out2));
log3 = evalc('run_psd_analysis(S2);');
verifyFalse(tc, contains(log3, 'failed'), log3);
verifySubstring(tc, log3, 'to compute: 0 (sensor), 0 (source)');
fam2 = readtable(fullfile(out2, 'Statistical analysis', 'summary.csv'), 'TextType', 'string');
verifyTrue(tc, any(startsWith(fam2.family, "psd_source_eloreta_vertexmean_")));
verifyFalse(tc, any(startsWith(fam2.family, "psd_source_eloreta_") & ~contains(fam2.family, "vertexmean")));
G2 = readtable(fullfile(out2, 'Statistical analysis', 'source_eloreta_vertexmean', ...
    'psd_source_eloreta_vertexmean_absolute_alpha_group_comparison.csv'), 'TextType', 'string');
occ2 = startsWith(G2.Unit, ["lateraloccipital", "cuneus", "pericalcarine", "lingual"]);
verifyTrue(tc, all(G2.g(occ2) > 0));
R2 = readtable(fullfile(out2, 'region_power_check.csv'), 'TextType', 'string');
verifyEqual(tc, R2.ratio_median, R.ratio_median, 'AbsTol', 1e-12);    % the same check either way
% the spectra are kept: a second run computes none, also in a session where
% Brainstorm's specparam is not yet on the path (its file is in the key)
p0 = path;  c2 = onCleanup(@() path(p0));
bst = fileparts(which('process_fooof'));
rmpath(bst);
S.figures = false;  S.comparisons = S.comparisons([]);  S.correlations = S.correlations([]);   % spectra only
S.psd.bands = struct('name', {'delta', 'theta'}, 'fmin', {1, 4}, 'fmax', {4, 7});   % delta: 2-4 Hz in the fit
verifyError(tc, @() run_psd_analysis(S), 'guard_outputs:other_settings');   % other settings: kept
P = load(fullfile(out, 'provenance_psd.mat'));
verifyTrue(tc, P.provenance.complete);                       % stored at the start, complete at the end
provenance = P.provenance;  provenance.complete = false;    % as a run that stopped early leaves it
save(fullfile(out, 'provenance_psd.mat'), 'provenance');
try
    run_psd_quietly(S);
    verifyFail(tc, 'the PSD analysis replaced the outputs of an unfinished run of other settings');
catch err
    verifyEqual(tc, err.identifier, 'guard_outputs:other_settings');
    verifySubstring(tc, err.message, 'did not finish');
end
provenance = P.provenance;
save(fullfile(out, 'provenance_psd.mat'), 'provenance');
S.replace_outputs = true;                                   % (or S.analysis_name: next to them)
log2 = evalc('run_psd_analysis(S);');
verifySubstring(tc, log2, 'to compute: 0 (sensor), 0 (source)');
w2 = regexprep(log2, '\s+', ' ');                          % warnings may be wrapped
verifySubstring(tc, w2, 'Periodic power of delta (16 of 16 recordings) starts within 2 Hz of the start');
verifyFalse(tc, contains(w2, 'theta ('));                    % theta starts at 4 Hz, 2 Hz into the fit
Q2 = readtable(fullfile(out, 'recordings.csv'), 'TextType', 'string');
verifyEqual(tc, Q2.near_fit_start, repmat("delta", 16, 1));
verifyEqual(tc, truth.n_per_group, [8 8]);
end

function test_spectral_covariate_on_a_fresh_run(tc)
% a covariate from the spectral profile (the statistics compute it, after the PSD): on
% a fresh run it is not yet in the subject table, so the PSD statistics
% compute the profile first. With S.spectral_profile
% false: an error that names it. The log gives the sample sizes and the
% permutation resolution; its lines count q within each family
S = tc.TestData.S;
folder = alpha_dataset(S);
S.data = folder;
S.file_pattern = {'sub-*/eeg/*_eeg.set'};
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(folder, 'participants.tsv');
S.id_column = 'participant_id';
S.results = fullfile(tempdir, 'psd_test_results');
S.run_name = 'spectral_covariate';
S.n_perm = 200;  S.figures = false;  S.spectral_profile = true;
S.psd.n_perm = 150;                                                % its own
S.psd.levels = {'sensor'};  S.psd.measures = {'relative'};  S.psd.cluster.run = false;
S.psd.bands = struct('name', 'alpha', 'fmin', 7, 'fmax', 13);
S.covariates = {'age', 'exponent_all'};
S.correlations = S.correlations([]);  S.covariate_sets = S.covariate_sets([]);
csv = fullfile(S.results, 'Connectivity', 'spectral_profile.csv');
if isfile(csv), delete(csv); end                                   % as on a fresh run
out = fullfile(S.results, 'PSD', S.run_name);
c = onCleanup(@() rmdir_if(out));
log = evalc('run_psd_analysis(S);');
verifySubstring(tc, log, 'exponent_all come from the spectral profile: computed first');
verifySubstring(tc, log, 'Sample sizes');
verifySubstring(tc, log, 'Permutation resolution');
verifySubstring(tc, log, 'PSD statistics, 150 permutations');
verifySubstring(tc, log, 'within-family q < 0.05');
verifyTrue(tc, isfile(csv));
G = readtable(fullfile(out, 'Statistical analysis', 'sensor', 'psd_sensor_relative_alpha_group_comparison.csv'), ...
    'TextType', 'string');
verifyTrue(tc, all(G.StatisticalTest == "ANCOVA (age, exponent_all), Welch-type G, Freedman-Lane permutations"));
verifyTrue(tc, all(isfinite(G.p_unc)));
verifyEqual(tc, G.p_unc * 151, round(G.p_unc * 151), 'AbsTol', 1e-9);   % S.psd.n_perm, not S.n_perm
verifyTrue(tc, all(ismember({'p_maxT_family', 'family_p', 'p_bb', 'significant'}, G.Properties.VariableNames)));
S.spectral_profile = false;
verifyError(tc, @() prepare_spectral_covariates(S), 'prepare_spectral_covariates:off');
end

function test_cluster_scatter_as_tested(tc)
% psd_partial_values: the score and the measure residualised on the
% covariates the test used (its Covariates column), on the set's subjects,
% so that their r is the tested partial r; a measure's own covariate left
% out by the test is left out of the figure too
rs = RandStream('mrg32k3a', 'Seed', 7);
n = 30;
id = compose("S%02d", (1:n)');
T = table(id, [repmat("patient", 20, 1); repmat("control", 10, 1)], 20 + 40 * rand(rs, n, 1), ...
    repmat(["F"; "M"], n / 2, 1), randn(rs, n, 1), randn(rs, n, 1), ...
    'VariableNames', {'ID', 'group', 'age', 'sex', 'alpha_pw_post', 'score'});
T.score(3) = 0;
y = 0.5 * T.score + 0.03 * T.age + 0.4 * T.alpha_pw_post + 0.5 * randn(rs, n, 1);
ids = flipud(id);  ids(end + 1) = "S99";                    % another order, one recording without a row
yr = [flipud(y); 1];
S = struct('id_column', 'ID', 'categorical_covariates', {{}}, ...
    'correlations', struct('name', 'Scores', 'columns', '^score$', 'subjects', {{'group', '==', 'patient'}}, ...
    'covariates', {{'age', 'alpha_pw_post'}}, 'zero_as_missing', false), ...
    'covariate_sets', struct('name', 'by sex', 'correlations', 'Scores', 'covariates', {{'age', 'sex'}}, 'columns', ''));
pat = T.group == "patient";
[x, yy, adj] = psd_partial_values(S, T, ids, "score", yr, "Scores", "age");   % alpha_pw_post left out by the test
in = ~isnan(x) & ~isnan(yy);
verifyEqual(tc, nnz(in), 20);                                 % the patients, not the recording without a row
verifyEqual(tc, corr(x(in), yy(in)), partialcorr(T.score(pat), y(pat), T.age(pat)), 'AbsTol', 1e-12);
verifyEqual(tc, adj, ' (adjusted for age)');
[x, yy] = psd_partial_values(S, T, ids, "score", yr, "Scores", string(missing));   % not found: the set's
in = ~isnan(x) & ~isnan(yy);
verifyEqual(tc, corr(x(in), yy(in)), partialcorr(T.score(pat), y(pat), [T.age(pat), T.alpha_pw_post(pat)]), ...
    'AbsTol', 1e-12);
[x, yy, adj] = psd_partial_values(S, T, ids, "score", yr, "by sex", "age, sex=m");   % a covariate set (text levels lower case, as the test names them)
in = ~isnan(x) & ~isnan(yy);
verifyEqual(tc, corr(x(in), yy(in)), partialcorr(T.score(pat), y(pat), [T.age(pat), double(T.sex(pat) == "M")]), ...
    'AbsTol', 1e-12);
verifyEqual(tc, adj, ' (adjusted for age, sex=m)');
[x, ~, adj] = psd_partial_values(S, T, ids, "score", yr, "Scores", "none");
verifyEqual(tc, adj, ' (no covariate of the set used for this measure)');
verifyEqual(tc, x(ids == "S03"), 0);                          % a score of 0 kept
S.correlations.zero_as_missing = true;
x = psd_partial_values(S, T, ids, "score", yr, "Scores", "none");
verifyTrue(tc, isnan(x(ids == "S03")));                       % as the test reads it
verifyTrue(tc, all(isnan(x(ismember(ids, T.ID(~pat))))));     % controls: not in the set
end

function test_failures_and_fresh_folder(tc)
% a failing step of the PSD analysis is returned, listed in failures.csv
% and stops it with S.stop_on_error; each run starts from an empty
% results/PSD/<run> (no tables of an earlier run are left); a recording that
% fails is saved without a key, so the next run tries it again
S = tc.TestData.S;
folder = alpha_dataset(S);
S.data = folder;
S.file_pattern = {'sub-*/eeg/*_eeg.set'};
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(folder, 'participants.tsv');
S.id_column = 'participant_id';
S.results = fullfile(tempdir, 'psd_test_failures');
c = onCleanup(@() rmdir_if(S.results));
S.run_name = 'failing';
S.n_perm = 100;  S.figures = false;
S.psd.levels = {'sensor'};  S.psd.measures = {'relative'};  S.psd.cluster.run = false;
S.psd.bands = struct('name', 'alpha', 'fmin', 7, 'fmax', 13);
S.correlations = S.correlations([]);  S.covariate_sets = S.covariate_sets([]);
S.covariates = {'exponent_all'};  S.spectral_profile = false;   % its statistics fail (no spectral profile:
                                                                % the check of the subject table stops them)
out = fullfile(S.results, 'PSD', S.run_name);
stale = fullfile(out, 'Statistical analysis', 'summary.csv');
mkdir(fileparts(stale));  fclose(fopen(stale, 'w'));
failures = [];
log = evalc('failures = run_psd_analysis(S);');
verifySize(tc, failures, [1 2]);
verifyEqual(tc, failures(1, 1), "PSD statistics");
verifySubstring(tc, log, 'WITH 1 FAILURE(S)');
F = readtable(fullfile(out, 'failures.csv'), 'TextType', 'string', 'Delimiter', ',');
verifyEqual(tc, F.what, "PSD statistics");
verifyFalse(tc, isfile(stale));
S.stop_on_error = true;
verifyError(tc, @() run_psd_quietly(S), 'check_subject_table:column');
% a recording that fails: kept without a key, computed again next time
S.stop_on_error = false;  S.covariates = {};
S.min_channels = 500;
evalc('psd_spectra(S);');
d = dir(fullfile(S.results, 'PSD', 'spectra', 'sensor', '*.mat'));
verifyNumElements(tc, d, 16);
w = load(fullfile(d(1).folder, d(1).name));
verifyTrue(tc, isfield(w.r, 'error'));
verifyEqual(tc, w.key, '');
log2 = evalc('psd_spectra(S);');
verifySubstring(tc, log2, 'to compute: 16 (sensor)');
end

function test_region_key_follows_lcmv_kappa(tc)
% LCMV's truncation (S.lcmv_kappa) is in the key of the regions' spectra
% (changing it does not reuse spectra of the other value)
S = tc.TestData.S;
folder = alpha_dataset(S);
S.data = folder;
S.file_pattern = {'sub-control01/eeg/*_eeg.set', 'sub-patient01/eeg/*_eeg.set'};
S.results = fullfile(tempdir, 'psd_test_kappa');
c = onCleanup(@() rmdir_if(S.results));
S.inv = {'lcmv'};  S.psd.vertex_maps = false;
log1 = evalc('psd_spectra(S);');
verifySubstring(tc, log1, 'to compute: 2 (sensor), 2 (source)');
S.lcmv_kappa = 40;
log2 = evalc('psd_spectra(S);');
verifySubstring(tc, log2, 'to compute: 0 (sensor), 2 (source)');
log3 = evalc('psd_spectra(S);');
verifySubstring(tc, log3, 'to compute: 0 (sensor), 0 (source)');
end

function test_grid_off_the_recording_bins(tc)
% a segment whose length x sampling rate puts the recording's bins off the
% grid (2.3 s: the grid's 1 Hz is not a bin): the spectra are computed two
% bins beyond S.psd.freq_range and interpolated onto the grid, so the
% recording is not left out
S = tc.TestData.S;
folder = alpha_dataset(S);
S.data = folder;
S.file_pattern = {'sub-control01/eeg/*_eeg.set'};
S.results = fullfile(tempdir, 'psd_test_grid');
c = onCleanup(@() rmdir_if(S.results));
S.psd.levels = {'sensor'};  S.psd.vertex_maps = false;
S.psd.segment = 2.3;
evalc('psd_spectra(S);');
d = dir(fullfile(S.results, 'PSD', 'spectra', 'sensor', '*.mat'));
verifyNumElements(tc, d, 1);
w = load(fullfile(d(1).folder, d(1).name));
verifyFalse(tc, isfield(w.r, 'error'));
verifyEqual(tc, w.r.freq, psd_grid(S.psd), 'AbsTol', 1e-9);   % one level per file
verifyTrue(tc, all(isfinite(w.r.pow(:))));
end

function test_band_left_out_as_in_stage1(tc)
% an anchored band that a recording cannot have is not computed, by stage
% 1's rule (band_left_out): delta_iaf, 1 Hz to IAF - 6, is 0.5 Hz wide at
% IAF 7.5 (left out) and 3 Hz at IAF 9; a band with an edge outside the
% spectra (0.5 Hz, below 1 Hz) is left out too; NaN where left out
S = tc.TestData.S;
o = S.psd;
o.bands = struct('name', {'delta_iaf', 'alpha', 'low'}, 'fmin', {1, 7, 0.5}, 'fmax', {'iaf-6', 13, 4});
f = 1:0.25:45;
P = repmat(1 ./ f, 2, 1);
M = psd_measures(f, P, [], o, 7.5, S.iaf);
verifyEqual(tc, M.left_out, [true false true]);
verifyTrue(tc, all(isnan(M.absolute(:, [1 3])), 'all'));
verifyTrue(tc, all(isfinite(M.absolute(:, 2))));
M = psd_measures(f, P, [], o, 9, S.iaf);
verifyEqual(tc, M.left_out, [false false true]);
verifyTrue(tc, all(isfinite(M.absolute(:, 1))));
end

function run_psd_quietly(S) %#ok<INUSD> (used by evalc)
evalc('run_psd_analysis(S);');
end

function test_cross_spectra(tc)
% psd_cross_spectra: its diagonal is psd_welch's (pwelch's) spectra, the whole
% matrix MATLAB's cpsd ('mimo') of each piece weighted as psd_welch weights
% them; 0 Hz to Nyquist and an odd segment length too
fs = 256;  rs = RandStream('mrg32k3a', 'Seed', 3);
X = randn(rs, 6, fs * 100);  X(2, :) = X(2, :) + 0.7 * X(1, :);
seg = [1 9000; 9001 15000; 15001 size(X, 2)];
[C, f, n] = psd_cross_spectra(X, fs, seg, 4, 0.5, [1 45]);
[P, f2, n2] = psd_welch(X, fs, seg, 4, 0.5, [1 45]);
verifyEqual(tc, f, f2);
verifyEqual(tc, n, n2);
verifyEqual(tc, diagonals(C), P, 'RelTol', 1e-12);
L = 4 * fs;  acc = 0;  ns = 0;
for p = 1:size(seg, 1)
    x = X(:, seg(p, 1):seg(p, 2))';  x = x - mean(x, 1);
    k = fix((size(x, 1) - L / 2) / (L / 2));
    [Cp, fc] = cpsd(x, x, hann(L), L / 2, L, fs, 'mimo');
    acc = acc + k * real(Cp);  ns = ns + k;
end
keep = fc >= 1 - 1e-9 & fc <= 45 + 1e-9;
verifyEqual(tc, C, permute(acc(keep, :, :) / ns, [2 3 1]), 'AbsTol', 1e-12 * max(abs(C(:))));
verifyEqual(tc, C, permute(C, [2 1 3]));
for fs2 = [250 255]                                       % segments of 750 and 765 samples
    Z = randn(rs, 3, fs2 * 30);
    [C2, f3] = psd_cross_spectra(Z, fs2, [1 size(Z, 2)], 3, 0.5, [0 fs2 / 2]);
    [P2, f4] = psd_welch(Z, fs2, [1 size(Z, 2)], 3, 0.5, [0 fs2 / 2]);
    verifyEqual(tc, f3, f4, 'AbsTol', 1e-9);
    verifyEqual(tc, diagonals(C2), P2, 'RelTol', 1e-12);
end
verifyError(tc, @() psd_cross_spectra(X, fs, [1 500], 4, 0.5, [1 45]), 'psd_cross_spectra:pieces');
end

function test_vertex_spectra(tc)
% psd_vertex_spectra: the PSD of every source's signal w' X (psd_welch of it)
% without computing it, for eLORETA, wMNE and LCMV, normal and free
% orientation (free: the sum of the three); each region's mean of them; at
% least the power of the region's sign-flipped mean signal (no cancellation);
% for eLORETA equal to FieldTrip's source power from the cross-spectra
% (ft_inverse_eloreta with these filters; free orientation: FieldTrip keeps
% the dominant orientation's power, the largest eigenvalue, here the sum)
% and to Brainstorm's PSD of the source map and of a scout (brainstorm_psd)
S = tc.TestData.S;
[~, lf] = get_ftHeadmodel_and_ftLeadfield('EEGLAB_61', 'Desikan_Killiany_68', S);
el = get_ftElec('EEGLAB_61');
Cx = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'tess_cortex_pial_low.mat'), 'VertNormals');
A = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat'));
lf.leadfield = cellfun(@(g) g - mean(g, 1), lf.leadfield, 'UniformOutput', false);
rs = RandStream('mrg32k3a', 'Seed', 5);
fs = 128;
X = randn(rs, 61, 61) * randn(rs, 61, fs * 60);           % correlated channels
X = X - mean(X, 1);
seg = [1 size(X, 2)];
C = psd_cross_spectra(X, fs, seg, 2, 0.5, [1 40]);
vert = arrayfun(@(sc) sc.Vertices(:)', A.Scouts(:)', 'UniformOutput', false);
r = 5;
pick = unique([vert{r}(1:3), 1, 7000, 15002]);
for o = {'normal', 'free'}
    free = strcmp(o{1}, 'free');
    F = get_inverse_solution(X, fs, eye(61), [], lf, el, Cx.VertNormals, {'eloreta', 'wmne', 'lcmv'}, ...
        struct('orientation', o{1}));
    for iv = 1:3
        W = reshape(F(iv, :, :), size(F, 2), size(F, 3));
        [Pm, Pv] = psd_vertex_spectra(W, C, vert, free);
        verifyEqual(tc, size(Pv, 1), numel(Cx.VertNormals) / 3);
        verifyEqual(tc, Pv(pick, :), brute(W, X, pick, free, fs, seg), 'RelTol', 1e-9);
        verifyEqual(tc, Pm(r, :), mean(brute(W, X, vert{r}, free, fs, seg), 1), 'RelTol', 1e-9);
        if ~free                                          % the sign-flipped mean: never more
            op = get_scouts_timeseries(W, 'Desikan_Killiany_68');
            Ps = psd_welch(op * X, fs, seg, 2, 0.5, [1 40]);
            verifyLessThanOrEqual(tc, Ps, Pm * (1 + 1e-9));
            verifyLessThan(tc, median(Ps(:) ./ Pm(:)), 0.9);   % and less in most regions
        end
        if iv == 1                                        % FieldTrip's eLORETA power
            k = 1 + 2 * free;                              % rows per source
            sm = struct('pos', zeros(numel(pick), 3), 'inside', true(numel(pick), 1));
            sm.filter = arrayfun(@(v) W(k * v + (1 - k:0), :), pick(:), 'UniformOutput', false);
            est = ft_inverse_eloreta(sm, [], [], [], C, 'keepmom', 'no');
            if free
                verifyLessThanOrEqual(tc, est.pow, Pv(pick, :) * (1 + 1e-9));
                verifyGreaterThanOrEqual(tc, est.pow, Pv(pick, :) / 3 * (1 - 1e-9));   % the largest of three
            else
                verifyEqual(tc, est.pow, Pv(pick, :), 'RelTol', 1e-10);
            end
            brainstorm_psd(tc, W, X, fs, free, vert{r});
        end
    end
end
end

function brainstorm_psd(tc, W, X, fs, free, v)
% Brainstorm's PSD of a source map (process_psd on an imaging kernel calls
% bst_psd with the kernel; free orientation: bst_source_orient 'sum'; a
% scout with ClusterFuncTime 'after': bst_scout_value 'mean' of its sources'
% PSDs) equal to psd_vertex_spectra on cross-spectra of Brainstorm's own
% segments (Hamming, the mean of each removed, 'physical' units)
bst = fileparts(fileparts(which('bst_bandpass_hfilter')));       % brainstorm3/toolbox
p0 = path;  c = onCleanup(@() path(p0));                         % its folders for this check only
addpath(fullfile(bst, 'timefreq'), fullfile(bst, 'inverse'), fullfile(bst, 'process', 'functions'));
Pb = bst_psd(X, fs, 2, 50, [], W, 'mean', 'physical');            % sources x 1 x frequencies
if free, Pb = bst_source_orient([], 3, [], Pb, 'sum', 'results'); end
Pb = permute(Pb, [1 3 2]);
L = round(2 * fs);  L = L - mod(L, 2);  ov = round(L * 50 / 100);
n = floor((size(X, 2) - ov) / (L - ov));
w = bst_window('hamming', L)';
nf = L / 2 + 1;
C = zeros(size(X, 1), size(X, 1), nf);
for k = 1:n
    x = X(:, (1:L) + (k - 1) * (L - ov));
    a = fft((x - mean(x, 2)) .* w, L, 2) * sqrt(2 / (fs * sum(w .^ 2)));
    a = a(:, 1:nf);
    a(:, [1 end]) = a(:, [1 end]) / sqrt(2);
    for f = 1:nf, C(:, :, f) = C(:, :, f) + real(a(:, f) * a(:, f)'); end
end
C = C / n;
Pc = permute(bst_psd(X, fs, 2, 50, [], [], 'mean', 'physical'), [1 3 2]);
verifyEqual(tc, cell2mat(arrayfun(@(f) diag(C(:, :, f)), 1:nf, 'UniformOutput', false)), Pc, 'RelTol', 1e-10);
[Pm, Pv] = psd_vertex_spectra(W, C, {v}, free);
verifyEqual(tc, Pv, Pb, 'RelTol', 1e-9);
Ps = cell2mat(arrayfun(@(f) bst_scout_value(Pb(v, f), 'mean'), 1:nf, 'UniformOutput', false));
verifyEqual(tc, Pm, Ps, 'RelTol', 1e-9);
end

function P = brute(W, X, v, free, fs, seg)
% the PSD of each source v from its time series (three added when free)
rows = v(:)';
if free, rows = reshape(3 * rows + (-2:0)', 1, []); end
P = psd_welch(W(rows, :) * X, fs, seg, 2, 0.5, [1 40]);
if free, P = reshape(sum(reshape(P, 3, [], size(P, 2)), 1), [], size(P, 2)); end
end

function D = diagonals(C)
D = cell2mat(arrayfun(@(k) diag(C(:, :, k)), 1:size(C, 3), 'UniformOutput', false));
end

function [folder, truth] = alpha_dataset(S)
% 8 controls and 8 patients: every region carries 1/f activity and an
% alpha rhythm (8-12 Hz); in the patients the alpha of the occipital
% regions (lateral occipital, cuneus, pericalcarine, lingual) is 1.5 to
% 2.5 times stronger, and their score follows that gain. The 64 channels
% of sim.static_params, simulated once per computer in a temporary folder.
folder = fullfile(tempdir, 'psd_test_recordings');
version = 2;                                          % of this simulation: older copies are made again
if isfile(fullfile(folder, 'truth.mat'))
    w = load(fullfile(folder, 'truth.mat'));
    truth = w.truth;
    if isfield(truth, 'version') && truth.version == version, return; end
    rmdir(folder, 's');
end
p = sim.static_params(S);
fm = sim.forward_model(S);
[~, row] = ismember(lower(p.channels), lower(fm.labels));
fm.G = fm.G(row, :) - mean(fm.G(row, :), 1);
fm.labels = fm.labels(row);
g = sim.roi_patterns(fm, 0.01);
labels = {fm.scouts.Label};
occ = startsWith(labels, {'lateraloccipital', 'cuneus', 'pericalcarine', 'lingual'})';
rs = RandStream('mrg32k3a', 'Seed', 11);
fs = 256;  n = 60 * fs;
ids = strings(16, 1);  grp = strings(16, 1);  gain = ones(16, 1);
for k = 1:16
    patient = k > 8;
    grp(k) = "control";  if patient, grp(k) = "patient"; end
    ids(k) = sprintf('sub-%s%02d', grp(k), mod(k - 1, 8) + 1);
    if patient, gain(k) = 1.5 + (k - 9) / 7; end         % 1.5 to 2.5
    a = 0.6 * ones(numel(labels), 1);
    a(occ) = 1.2 * gain(k);
    background = g * sim.pink_noise(numel(labels), n, fs, rs);
    X = background + g * (a .* sim.band_noise(numel(labels), n, fs, [8 12], rs));
    X = X + 0.05 * std(background(:)) * randn(rs, size(X));   % sensor noise: not scaled by the alpha
    X = X - mean(X, 1);
    if k == 1, scale = 10 / std(background(:)); end     % microvolts: the same scale for everyone
    X = scale * X;
    sim.write_eeg(fullfile(folder, char(ids(k)), 'eeg', char(ids(k) + "_task-rest_eeg")), X, fs, fm.labels, 'set');
end
score = nan(16, 1);
score(9:16) = round(20 + 8 * (gain(9:16) - 2) + randn(rs, 8, 1), 1);
T = table(ids, grp, round(25 + 3 * randn(rs, 16, 1), 1), score, 'VariableNames', {'participant_id', 'group', 'age', 'score'});
writetable(T, fullfile(folder, 'participants.tsv'), 'FileType', 'text', 'Delimiter', '\t');
truth = struct('ids', ids, 'group', grp, 'gain', gain, 'occipital', {labels(occ)}, 'n_per_group', [8 8], ...
    'version', version);
save(fullfile(folder, 'truth.mat'), 'truth');
end

function rmdir_if(d)
if isfolder(d), rmdir(d, 's'); end
end
