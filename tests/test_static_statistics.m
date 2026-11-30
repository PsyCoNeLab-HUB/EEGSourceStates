function tests = test_static_statistics
%TEST_STATIC_STATISTICS The static analyses on synthetic matrices: features, reliability, enrichment, NBS.
%   From the pipeline folder:  results = runtests('tests/test_static_statistics.m')
%   Matrices of the 68 Desikan-Killiany regions made here (no stage 1):
%   20 recordings, the second group with stronger connectivity inside the
%   default mode network (DMN); the features are checked against their
%   definitions and the edge tests must find the planted network.
%   The network colours and the legend of the connectograms. The
%   spectral profile's measures from known spectra.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
S = setup_toolboxes(static_test_settings());
S.nbs = struct('thresh', 3.1, 'perms', 500, 'size', 'extent');
S.enrichment = struct('n_perm', 2000);                % p >= 1 / 2001: q of 28 blocks can be below 0.05
A = load(fullfile(root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat'));
labels = {A.Scouts.Label};
nodes = load_network_table(S, labels);
tc.TestData.S = S;
tc.TestData.nodes = nodes;
tc.TestData.dmn = network_assignment(nodes) == "DMN";
tc.TestData.D = synthetic(labels, tc.TestData.dmn, 0.08, 7);
tc.TestData.D0 = synthetic(labels, tc.TestData.dmn, 0, 8);
tc.TestData.Gatlas = atlas_regions(S, labels, nodes);
tc.TestData.out = tempname;
mkdir(tc.TestData.out);                                     % for the tests that write into it directly
end

function teardownOnce(tc)
if ~isfield(tc.TestData, 'out'), return; end                % setupOnce stopped before its end
if isfolder(tc.TestData.out), rmdir(tc.TestData.out, 's'); end
end

%% Features
function test_feature_definitions(tc)
D = tc.TestData.D;  nodes = tc.TestData.nodes;
F = static_features(D, 1, nodes, {'global', 'networks', 'regions', 'power'});
n = 68;  r = 3;
W = squeeze(D.conn(1, :, :, r));
Wp = max(W, 0);                                             % graph metrics: the positive part
low = tril(true(n), -1);
v = @(f) F.value(F.id == D.ids(r) & F.feature == f);
verifyEqual(tc, v("Strength"), sum(Wp(:)) / n, 'AbsTol', 1e-12);          % mean node strength
G = gt_window_metrics(W);
verifyEqual(tc, v("ClustCoeff"), G.clustering, 'AbsTol', 1e-12);
verifyEqual(tc, v("CPL"), G.path_length, 'AbsTol', 1e-12);
dmn = tc.TestData.dmn;
B = W(dmn, dmn);
verifyEqual(tc, v("within_DMN"), mean(B(tril(true(nnz(dmn)), -1))), 'AbsTol', 1e-12);
lab = network_assignment(nodes);
B = W(lab == "VIS", lab == "DMN");
verifyEqual(tc, v("between_VIS_DMN"), mean(B(:)), 'AbsTol', 1e-12);
verifyEqual(tc, v("strength_" + regexprep(D.roi_labels{5}, '[^A-Za-z0-9]+', '_')), sum(Wp(5, :)), 'AbsTol', 1e-12);
verifyEqual(tc, v("logpower_all"), mean(log10(D.power(:, r))), 'AbsTol', 1e-12);
verifyEqual(tc, v("logpower_DMN"), mean(log10(D.power(dmn, r))), 'AbsTol', 1e-12);
fam = F(F.id == D.ids(1), :);
verifyEqual(tc, nnz(fam.family == "global"), 3);
verifyEqual(tc, nnz(fam.family == "networks"), 7 + 21);      % Yeo-7: 7 within, 21 between
verifyEqual(tc, nnz(fam.family == "regions"), 68);
verifyEqual(tc, nnz(fam.family == "power"), 8);
verifyTrue(tc, all(F.state == 0));
F1 = static_features(D, 1, nodes, {'global'}, 1);           % a half: the odd blocks
W1 = max(squeeze(D.halves(1, 1, :, :, r)), 0);
verifyEqual(tc, F1.value(F1.id == D.ids(r) & F1.feature == "Strength"), sum(W1(:)) / n, 'AbsTol', 1e-12);
verifyEqual(tc, v("Strength"), mean(Wp(low)) * (n - 1), 'AbsTol', 1e-12);   % = (n - 1) x mean connectivity
F0 = static_features(D, 1, table(), {'global', 'networks', 'regions', 'power'});   % no network table
verifyFalse(tc, any(F0.family == "networks"));
verifyEqual(tc, nnz(F0.family == "power" & F0.id == D.ids(1)), 1);
end

function test_dwpli_features_use_signed_weights(tc)
% dwPLI is centred on 0 without coupling (negative half the time): its
% strengths are the sums of all its weights (BCT strengths_und_sign:
% positive minus negative strength), not of the positive part, which the
% noise biases upwards; no clustering coefficient or
% path length (they need non-negative weights)
D = tc.TestData.D0;  nodes = tc.TestData.nodes;  n = 68;  r = 4;
D.measures = {'dwpli'};
D.conn = D.conn - 0.3;                                      % centred on 0: about half the weights negative
F = static_features(D, 1, nodes, {'global', 'networks', 'regions'});
W = squeeze(D.conn(1, :, :, r));
W(1:n + 1:end) = 0;
verifyGreaterThan(tc, nnz(W < 0), 0.3 * n * (n - 1));
v = @(f) F.value(F.id == D.ids(r) & F.feature == f);
verifyEqual(tc, sort(unique(F.feature(F.family == "global"))), "Strength");
verifyEqual(tc, v("Strength"), sum(W(:)) / n, 'AbsTol', 1e-12);
verifyEqual(tc, v("strength_" + regexprep(D.roi_labels{5}, '[^A-Za-z0-9]+', '_')), sum(W(5, :)), 'AbsTol', 1e-12);
Wp = max(W, 0);
verifyGreaterThan(tc, sum(Wp(:)) / n, v("Strength") + 1);  % the positive part: far above
D.measures = {'wpli'};                                      % other measures: the positive part
F = static_features(D, 1, nodes, {'global'});
verifyEqual(tc, F.value(F.id == D.ids(r) & F.feature == "Strength"), sum(Wp(:)) / n, 'AbsTol', 1e-12);
end

function test_dwpli_strength_equals_bct_signed(tc)
% the dwPLI strength against BCT's strengths_und_sign (positive minus
% negative strength), where BCT is installed in S.toolboxes/BCT (a test of
% its own, reported as skipped without BCT)
bct = fullfile(tc.TestData.S.toolboxes, 'BCT', '2019_03_03_BCT');
assumeTrue(tc, isfolder(bct), 'BCT not installed: the signed strength not compared with it');
if isempty(which('strengths_und_sign')), addpath(bct);  c = onCleanup(@() rmpath(bct)); end
D = tc.TestData.D0;  nodes = tc.TestData.nodes;  n = 68;  r = 4;
D.measures = {'dwpli'};
D.conn = D.conn - 0.3;
F = static_features(D, 1, nodes, {'global'});
W = squeeze(D.conn(1, :, :, r));
W(1:n + 1:end) = 0;
[Spos, Sneg] = strengths_und_sign(W);
verifyEqual(tc, F.value(F.id == D.ids(r) & F.feature == "Strength"), mean(Spos - Sneg), 'AbsTol', 1e-12);
end

function test_recordings_without_the_measure(tc)
% a recording whose matrix is NaN (stage 1 could not compute the measure,
% e.g. the symmetric orthogonalisation with fewer independent signals than
% regions): its connectivity features are NaN, missing in the tests (not
% 0), its power kept; the NBS leaves it out with a warning (its edges do
% not enter the statistic as 0); the reliability uses the
% other recordings
S = tc.TestData.S;  S.nbs.perms = 50;  S.enrichment.n_perm = 50;  S.figures = false;
D = tc.TestData.D;  nodes = tc.TestData.nodes;  n = 68;
A = nan(n);  A(1:n + 1:end) = 0;
D.conn(1, :, :, 3) = A;  D.halves(:, 1, :, :, 3) = repmat(reshape(A, [1 1 n n]), 2, 1);
F = static_features(D, 1, nodes, {'global', 'networks', 'regions', 'power'});
x = F(F.id == D.ids(3), :);
verifyTrue(tc, all(isnan(x.value(x.family ~= "power"))));
verifyTrue(tc, all(isfinite(x.value(x.family == "power"))));
verifyTrue(tc, all(isfinite(F.value(F.id ~= D.ids(3)))));
R = static_reliability(D, 1, nodes, {'global'});
verifyEqual(tc, R.n(R.feature == "Strength"), 19);
T = table(D.ids, repmat("control", 20, 1), 'VariableNames', {S.id_column, S.group_column});
T.(S.group_column)(D.group == 2) = "patient";
out = fullfile(tc.TestData.out, 'nan_recording');
Rn = verifyWarning(tc, @() compute_NBS_analysis(S, D, 1, T, nodes, tc.TestData.Gatlas, out, 'full'), ...
    'compute_NBS_analysis:not_computed');
verifyTrue(tc, istable(Rn));
E = readtable(fullfile(out, 'edges_patient_control_full.csv'), 'TextType', 'string');
verifyTrue(tc, all(isfinite(E.mean_A)) && all(isfinite(E.mean_B)));
end

function test_reliability_needs_half_of_the_recordings(tc)
% a split-half reliability only from at least max(3, half of the
% recordings) recordings with both halves: 9 of 20 give NaN with the
% reason and a warning, 10 of 20 a value
D = tc.TestData.D;  nodes = tc.TestData.nodes;  n = 68;
D.halves(2, 1, :, :, 1:11) = NaN;
R = verifyWarning(tc, @() static_reliability(D, 1, nodes, {'global'}), 'static_reliability:few');
verifyTrue(tc, all(isnan(R.r(R.family ~= "edges"))) && all(isnan(R.r_sb)));
verifyEqual(tc, unique(R.n), 9);
verifyTrue(tc, all(contains(R.note, "9 of 20 recordings with both halves, fewer than 10")));
D.halves(2, 1, :, :, 11) = D.halves(1, 1, :, :, 11);
R = verifyWarningFree(tc, @() static_reliability(D, 1, nodes, {'global'}));
verifyEqual(tc, R.n(R.feature == "Strength"), 10);
verifyTrue(tc, all(isfinite(R.r_sb(R.family == "edges"))) && all(isfinite(R.r(R.family == "global"))));
verifyEqual(tc, size(D.halves, 3), n);
end

function test_no_feature_families(tc)
% S.static_families empty (the edges only): an empty feature table with
% its columns, and the reliability of the edges and patterns
D = tc.TestData.D;  nodes = tc.TestData.nodes;
F = static_features(D, 1, nodes, {});
verifyEqual(tc, height(F), 0);
verifyEqual(tc, F.Properties.VariableNames, {'id', 'family', 'feature', 'state', 'value'});
verifyEqual(tc, height(static_features(D, 1, table(), {'networks'})), 0);   % no network table: none either
R = static_reliability(D, 1, nodes, {});
verifyEqual(tc, unique(R.family), ["edges"; "pattern"]);
end

function test_graph_metrics_equal_bct(tc)
% the definitions of the Brain Connectivity Toolbox (not needed by the
% static analyses; the test runs where BCT is installed, in S.toolboxes/BCT)
bct = fullfile(tc.TestData.S.toolboxes, 'BCT', '2019_03_03_BCT');
assumeTrue(tc, isfolder(bct), 'BCT not installed: graph metrics not compared with it');
added = isempty(which('clustering_coef_wu'));
if added
    addpath(bct);
    c = onCleanup(@() rmpath(bct));
end
rs = RandStream('mrg32k3a', 'Seed', 9);
n = 12;  W = zeros(n, n, 3);
for k = 1:3
    A = rand(rs, n);  A = (A + A') / 2;  A(1:n + 1:end) = 0;  W(:, :, k) = A;
end
W(1, 2, 3) = -0.2;  W(2, 1, 3) = -0.2;                      % a negative weight: its positive part (0)
G = gt_window_metrics(W);
for k = 1:3
    A = max(W(:, :, k), 0);
    verifyEqual(tc, G.strength(k), mean(strengths_und(A)), 'AbsTol', 1e-12);
    verifyEqual(tc, G.clustering(k), mean(clustering_coef_wu(A)), 'AbsTol', 1e-12);
    verifyEqual(tc, G.path_length(k), charpath(distance_wei(weight_conversion(A, 'lengths')), 0, 0), 'AbsTol', 1e-12);
end
end

%% Reliability
function test_reliability(tc)
% halves = the matrix plus independent noise: the split-half r of a
% feature is var(signal) / (var(signal) + var(noise)), and identical halves
% give 1
D = tc.TestData.D;  nodes = tc.TestData.nodes;
R = static_reliability(D, 1, nodes, {'global', 'networks'});
verifyEqual(tc, R.Properties.VariableNames, {'family', 'feature', 'n', 'r', 'r_sb', 'r_within_groups', 'note'});
w = R(R.feature == "within_DMN", :);
verifyGreaterThan(tc, w.r, 0.8);
verifyEqual(tc, w.r_sb, 2 * w.r / (1 + w.r), 'AbsTol', 1e-12);
verifyTrue(tc, all(isnan(R.r_within_groups)));             % without the groups
% with the groups: the planted group difference in the DMN
% raises the pooled r; within the groups it is r of the recordings' own
% variation, the halves of each group centred
g = ["A"; "B"];  g = g(D.group);
Rg = static_reliability(D, 1, nodes, {'global', 'networks'}, g);
wg = Rg(Rg.feature == "within_DMN", :);
verifyEqual(tc, wg.r, w.r, 'AbsTol', 1e-12);
verifyLessThan(tc, wg.r_within_groups, wg.r);
F1 = static_features(D, 1, nodes, {'networks'}, 1);  F2 = static_features(D, 1, nodes, {'networks'}, 2);
a = F1.value(F1.feature == "within_DMN");  b = F2.value(F2.feature == "within_DMN");
for k = 1:2
    m = D.group == k;
    a(m) = a(m) - mean(a(m));  b(m) = b(m) - mean(b(m));
end
verifyEqual(tc, wg.r_within_groups, corr(a, b), 'AbsTol', 1e-12);
verifyEqual(tc, R.r(R.feature == "identification"), 1);      % every recording has its own pattern
D.halves(2, :, :, :, :) = D.halves(1, :, :, :, :);
R = static_reliability(D, 1, nodes, {'global'});
verifyEqual(tc, R.r(R.feature == "Strength"), 1, 'AbsTol', 1e-12);
verifyEqual(tc, R.r_sb(R.feature == "edge r_sb, median"), 1, 'AbsTol', 1e-12);
D.halves(2, :, :, :, :) = 1 - D.halves(1, :, :, :, :);      % halves that disagree: r < 0, r_sb = r
R = static_reliability(D, 1, nodes, {'global'});
r = R.r(R.feature == "Strength");
verifyLessThan(tc, r, -0.99);
verifyEqual(tc, R.r_sb(R.feature == "Strength"), r);         % 2r / (1 + r) would give NaN or values below -1
verifyLessThan(tc, R.r_sb(R.feature == "edge r_sb, median"), 0);
end

function test_leverage_and_skipped_bands(tc)
% a score with a recording of high leverage warns (the HC3
% permutation test can reject too often with an extreme score and a
% spread that changes with it), not with the wild bootstrap or Spearman;
% the wild bootstrap warns when its distinct draws are fewer than S.n_perm;
% recordings left out of an anchored band are counted per group; the sign
% flips of a comparison warn when their distinct draws are fewer than S.n_perm
d = tempname;  mkdir(fullfile(d, 'Connectivity'));  c = onCleanup(@() rmdir(d, 's'));
ids = "s" + (1:30)';
skipped = strings(30, 1);  skipped([1 2 4 6]) = "alpha_iaf";  skipped(28) = "alpha_iaf theta_iaf";
summary = fullfile(d, 'Connectivity', 'stage1_summary.csv');
writetable(table(ids + "_rest.set", repmat("ok", 30, 1), skipped, 'VariableNames', {'file', 'status', 'bands_skipped'}), ...
    summary);
grp = repmat(["HV"; "SZ"], 15, 1);                   % s1 HV, s2 SZ, ...
score = (1:30)' / 30;  score(5) = 40;                % one extreme score
f = fullfile(d, 'subjects.csv');
writetable(table(ids, grp, score, 'VariableNames', {'ID', 'grp', 'PANSS'}), f);
S = tc.TestData.S;
S.results = d;  S.subs_info = f;  S.id_column = 'ID';  S.id_regexp = '^([^_]+)';
S.group_column = 'grp';  S.groups = {'HV', 'SZ'};  S.spectral_profile = false;  S.iaf_used = false;
S.comparisons = struct('name', 'SZ - HV', 'A', {{'grp', '==', 'SZ'}}, 'B', {{'grp', '==', 'HV'}});
S.covariates = {};
S.correlations = struct('name', 'Symptoms', 'columns', '^PANSS$', 'subjects', {{}}, 'covariates', {{}}, ...
    'zero_as_missing', false);
S.covariate_sets = struct('name', {}, 'correlations', {}, 'covariates', {}, 'columns', {});
S.correlation_type = 'pearson';  S.correlation_test = 'permutation';
verifyWarning(tc, @() check_sample_sizes(S), 'run_statistics:leverage');
lastwarn('');  evalc('check_sample_sizes(S)');  [msg, id] = lastwarn();   % the correlations come last
verifyEqual(tc, id, 'run_statistics:leverage');
verifySubstring(tc, msg, 'PANSS (h = ');
for o = {{'correlation_test', 'wild_bootstrap'}, {'correlation_type', 'spearman'}}
    So = S;  So.(o{1}{1}) = o{1}{2};
    lastwarn('');  evalc('check_sample_sizes(So)');  [~, id] = lastwarn();
    verifyNotEqual(tc, id, 'run_statistics:leverage');
end
S.correlation_test = 'wild_bootstrap';  S.n_perm = 20000;   % 30 recordings: 2^29 distinct draws
lastwarn('');  evalc('check_sample_sizes(S)');  [~, id] = lastwarn();
verifyNotEqual(tc, id, 'run_statistics:wild_bootstrap_draws');
S.correlations.subjects = {'grp', '==', 'SZ'};             % 15 recordings: 2^14 = 16384 < 20000 draws
verifyWarning(tc, @() check_sample_sizes(S), 'run_statistics:wild_bootstrap_draws');
lastwarn('');  evalc('check_sample_sizes(S)');  msg = lastwarn();
verifySubstring(tc, msg, '2^(n - 1) = 16384');
S.correlation_test = 'permutation';
lastwarn('');  evalc('check_sample_sizes(S)');  [~, id] = lastwarn();
verifyNotEqual(tc, id, 'run_statistics:wild_bootstrap_draws');
S.correlations = S.correlations([]);
verifyWarning(tc, @() check_sample_sizes(S), 'run_statistics:bands_skipped');
lastwarn('');  evalc('check_sample_sizes(S)');  msg = lastwarn();       % the last band named: theta_iaf
verifySubstring(tc, msg, 'Band theta_iaf: left out of 1 recording(s)');
verifySubstring(tc, msg, 'SZ - HV: 1 of 15 and 0 of 15');               % s28
skipped(28) = "alpha_iaf";
writetable(table(ids + "_rest.set", repmat("ok", 30, 1), skipped, 'VariableNames', {'file', 'status', 'bands_skipped'}), ...
    summary);
lastwarn('');  evalc('check_sample_sizes(S)');  msg = lastwarn();
verifySubstring(tc, msg, 'Band alpha_iaf: left out of 5 recording(s)');
verifySubstring(tc, msg, 'SZ - HV: 4 of 15 and 1 of 15');               % s2, s4, s6, s28; s1
skipped(:) = "";                                     % the sign flips: 30 recordings, 2^29 distinct draws
writetable(table(ids + "_rest.set", repmat("ok", 30, 1), skipped, 'VariableNames', {'file', 'status', 'bands_skipped'}), ...
    summary);
S.group_test = 'sign_flip';  S.n_perm = 2 ^ 30;
verifyWarning(tc, @() check_sample_sizes(S), 'run_statistics:sign_flip_draws');
lastwarn('');  evalc('check_sample_sizes(S)');  msg = lastwarn();
verifySubstring(tc, msg, '2^(n - 1) = 536870912');
S.n_perm = 2 ^ 29;
lastwarn('');  evalc('check_sample_sizes(S)');  [~, id] = lastwarn();
verifyNotEqual(tc, id, 'run_statistics:sign_flip_draws');
S.group_test = 'permutation';  S.n_perm = 2 ^ 30;
lastwarn('');  evalc('check_sample_sizes(S)');  [~, id] = lastwarn();
verifyNotEqual(tc, id, 'run_statistics:sign_flip_draws');
end

function test_subject_table_text_and_missing_codes(tc)
% a covariate of numbers with one text value ("33 years") is an error
% naming it (read as text it would enter as one indicator per value);
% a usual missing-value code far from its column's values warns, once
d = tempname;  mkdir(d);  c = onCleanup(@() rmdir(d, 's'));
f = fullfile(d, 'subjects.csv');
age = string(20 + (1:12)');  age(3) = "33 years";
edu = 10 + mod((1:12)', 5);  edu(7) = -999;
writetable(table("s" + (1:12)', repmat(["HV"; "SZ"], 6, 1), age, edu, repmat(["F"; "M"; "M"], 4, 1), ...
    'VariableNames', {'ID', 'grp', 'Age', 'EDU', 'sex'}), f);
S = tc.TestData.S;
S.subs_info = f;  S.id_column = 'ID';  S.group_column = 'grp';
S.correlations = struct('name', {}, 'columns', {}, 'subjects', {}, 'covariates', {}, 'zero_as_missing', {});
S.covariate_sets = struct('name', {}, 'correlations', {}, 'covariates', {}, 'columns', {});
S.covariates = {'Age', 'sex'};
verifyError(tc, @() read_subject_table(S), 'read_subject_table:text_covariate');
try
    read_subject_table(S);
catch err
    verifySubstring(tc, err.message, '"33 years"');
end
S.categorical_covariates = {'Age'};                       % named as categories: no error
S.covariates = {'sex'};                                   % (Age not a covariate: no error either)
verifyWarning(tc, @() read_subject_table(S), 'read_subject_table:missing_codes');
lastwarn('');
T = read_subject_table(S);                               % once per file and session
[~, id] = lastwarn();
verifyNotEqual(tc, id, 'read_subject_table:missing_codes');
verifyEqual(tc, T.EDU(T.ID == "s7"), -999);              % used as a number: the warning says so
age(3) = "-";                                             % no digits: a missing value, no error
writetable(table("s" + (1:12)', repmat(["HV"; "SZ"], 6, 1), age, ...
    'VariableNames', {'ID', 'grp', 'Age'}), f);
S.categorical_covariates = {};  S.covariates = {'Age'};
T = read_subject_table(S);
verifyTrue(tc, isnumeric(T.Age) && isnan(T.Age(3)) && T.Age(4) == 24);
end

%% Edges: enrichment and NBS
function test_enrichment_finds_the_planted_network(tc)
S = tc.TestData.S;  D = tc.TestData.D;
n = 68;  W = reshape(D.conn(1, :, :, :), n, n, []);
grp = D.group == 2;
X = [ones(numel(grp), 1), double(grp)];
opt = struct('n_perm', S.enrichment.n_perm, 'seed', 1);   % as compute_NBS_analysis passes it (seed: S.seed)
[P, stat] = network_enrichment(W, X, grp, tc.TestData.nodes, tc.TestData.Gatlas, opt);
verifyEqual(tc, stat, stat.', 'AbsTol', 1e-12);
d = P(P.network_a == "DMN" & P.network_b == "DMN", :);
verifyGreaterThan(tc, d.z_random, 3);
verifyLessThan(tc, d.q_random, 0.05);
verifyLessThan(tc, d.p_spin, 0.01);                          % rotations of 20 of 68 regions overlap them:
verifyEqual(tc, max(P.z_spin), d.z_spin);                    % a wider null than random labels
verifyEqual(tc, d.n_edges, nnz(tc.TestData.dmn) * (nnz(tc.TestData.dmn) - 1) / 2);
verifyEqual(tc, height(P), 28);
other = P(~(P.network_a == "DMN" & P.network_b == "DMN"), :);
verifyFalse(tc, any(other.q_random < 0.05 & other.z_random > 0 & other.network_a ~= "DMN" & other.network_b ~= "DMN"));
D0 = tc.TestData.D0;                                         % no difference: nothing stands out
W0 = reshape(D0.conn(1, :, :, :), n, n, []);
P0 = network_enrichment(W0, X, grp, tc.TestData.nodes, tc.TestData.Gatlas, opt);
verifyLessThanOrEqual(tc, nnz(P0.q_spin < 0.05), 1);
end

function test_nbs_finds_the_planted_network(tc)
S = tc.TestData.S;  D = tc.TestData.D;
T = table(D.ids(:), string(tc.TestData.S.groups(D.group))', 'VariableNames', {'ID', 'group'});
out = fullfile(tc.TestData.out, 'planted');
[R, E] = compute_NBS_analysis(S, D, 1, T, tc.TestData.nodes, tc.TestData.Gatlas, out, 'full');
verifyTrue(tc, isfile(fullfile(out, 'NBS_full.csv')) && isfile(fullfile(out, 'NBS_full.mat')) && ...
    isfile(fullfile(out, 'enrichment_full.csv')) && isfile(fullfile(out, 'edges_patient_control_full.csv')));
up = R(R.contrast == "patient > control", :);
verifyNotEmpty(tc, up);
[~, i] = max(up.n_edges);
verifyLessThan(tc, up.p_both(i), 0.05);
verifyEqual(tc, up.p_both(i), min(1, 2 * up.p(i)), 'AbsTol', 1e-12);
regs = strtrim(split(up.regions(i), ';'));
verifyGreaterThan(tc, mean(ismember(regs, string(D.roi_labels(tc.TestData.dmn)))), 0.9);
down = R(R.contrast == "control > patient", :);
verifyTrue(tc, isempty(down) || all(down.p_both > 0.05));
verifyTrue(tc, any(E.network_a == "DMN" & E.network_b == "DMN" & E.q_random < 0.05));
Te = readtable(fullfile(out, 'edges_patient_control_full.csv'), 'TextType', 'string');
verifyEqual(tc, height(Te), 68 * 67 / 2);
verifyEqual(tc, Te.difference, Te.mean_A - Te.mean_B, 'AbsTol', 1e-12);
D0 = tc.TestData.D0;                                         % no difference
R0 = compute_NBS_analysis(S, D0, 1, T, tc.TestData.nodes, tc.TestData.Gatlas, fullfile(tc.TestData.out, 'null'), 'full');
verifyTrue(tc, isempty(R0) || all(R0.p_both > 0.05));
end

function test_nbs_paired_equals_nbsglm_exchange(tc)
% a paired comparison in the NBS (pair_by): the edges' t equal NBSglm's t of
% the condition in a model with one dummy per subject and GLM.exchange = the
% subject (NBS 1.2's repeated-measures design: the conditions swapped
% within each subject), and the p of the largest component agrees within
% Monte Carlo error (ours: all 2^10 sign patterns of the differences;
% NBSglm: 2000 random swaps), with the z of both on n - 1 df and the same
% threshold. With a covariate that changes between the two recordings
% (uncentred difference), the edges' t equal perm_paired_maxT's (validated
% against PALM -ise); a group x change comparison gives the Welch t of the
% changes (perm_ancova_maxT)
nbs = fileparts(which('NBSglm'));                    % the full NBS 1.2 (only NBSstats is shipped)
if isempty(nbs) && isfolder(fullfile(tc.TestData.S.toolboxes, 'NBS1.2')), nbs = fullfile(tc.TestData.S.toolboxes, 'NBS1.2'); end
assumeNotEmpty(tc, nbs, 'NBSglm (NBS 1.2) not found in <toolboxes>/NBS1.2: reference check skipped');
tc.applyFixture(matlab.unittest.fixtures.PathFixture(nbs, 'Position', 'end'));
[D, T] = paired_synthetic(tc, 0.06);
S = tc.TestData.S;  S.figures = false;  S.covariates = {};
S.nbs.perms = 2000;
S.comparisons = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
out = fullfile(tc.TestData.out, 'paired_nbs');
R = compute_NBS_analysis(S, D, 1, T, tc.TestData.nodes, tc.TestData.Gatlas, out, 'full');
Te = readtable(fullfile(out, 'edges_T1_T0_full.csv'), 'TextType', 'string');
n = 68;  m = 10;
lbl = string(D.roi_labels(:));
[~, a] = ismember(Te.region_a, lbl);  [~, b] = ismember(Te.region_b, lbl);
iu = find(triu(true(n), 1));
[~, col] = ismember(sub2ind([n n], min(a, b), max(a, b)), iu);
W = reshape(D.conn(1, :, :, :), n * n, []);
Y = W(iu, :)';                                       % recordings x edges, NBSglm's order
time1 = T.time == "T1";
[~, ~, subj] = unique(T.subject);
GLM = struct('perms', 2000, 'X', [dummyvar(subj), double(time1)], 'y', Y, ...
    'contrast', [zeros(1, m), 1], 'test', 'ttest', 'exchange', subj);
rng(11);
tg = NBSglm(GLM);
verifyEqual(tc, Te.G, tg(1, col)', 'AbsTol', 1e-9);
Zg = t_to_z(tg, m - 1);
STATS = struct('thresh', S.nbs.thresh, 'alpha', 1, 'N', n, 'test_stat', Zg, 'size', 'Extent');
[~, ncnt, con, pv] = evalc('NBSstats(STATS)');
up = R(R.contrast == "T1 > T0", :);
verifyNotEmpty(tc, up);
sz = cellfun(@nnz, con);
[~, i] = max(sz);  [~, j] = max(up.n_edges);
verifyEqual(tc, up.n_edges(j), sz(i));               % the same component (same observed z)
pg = (round(pv(i) * 2000) + 1) / 2001;
verifyLessThan(tc, abs(up.p(j) - pg), 4 * sqrt(pg * (1 - pg) / 1000) + 0.005);
verifyGreaterThan(tc, ncnt, 0);
% no change (p of the largest chance component near 0.9 in both)
[D0, T0] = paired_synthetic(tc, 0);
R0 = compute_NBS_analysis(S, D0, 1, T0, tc.TestData.nodes, tc.TestData.Gatlas, fullfile(out, 'null'), 'full');
W0 = reshape(D0.conn(1, :, :, :), n * n, []);
GLM.y = W0(iu, :)';
rng(11);
STATS.test_stat = t_to_z(NBSglm(GLM), m - 1);
[~, ~, con, pv] = evalc('NBSstats(STATS)');
up = R0(R0.contrast == "T1 > T0", :);
if ~isempty(up) && ~isempty(con)
    [~, i] = max(cellfun(@nnz, con));  [~, j] = max(up.n_edges);
    pg = (round(pv(i) * 2000) + 1) / 2001;
    verifyLessThan(tc, abs(up.p(j) - pg), 4 * sqrt(pg * (1 - pg) / 1000) + 0.005);
end
% with a covariate that changes between the recordings: perm_paired_maxT's t
S.comparisons.covariates = {'vig'};
compute_NBS_analysis(S, D, 1, T, tc.TestData.nodes, tc.TestData.Gatlas, fullfile(out, 'cov'), 'full');
Tc = readtable(fullfile(out, 'cov', 'edges_T1_T0_full.csv'), 'TextType', 'string');
[~, a] = ismember(Tc.region_a, lbl);  [~, b] = ismember(Tc.region_b, lbl);
[~, col] = ismember(sub2ind([n n], min(a, b), max(a, b)), iu);
r1 = find(time1);  r0 = find(~time1);
[~, o1] = sort(T.subject(r1));  [~, o0] = sort(T.subject(r0));
r1 = r1(o1);  r0 = r0(o0);
k = col(1:50);                                       % the 50 largest |z|
Rp = perm_paired_maxT(Y(r1, k), Y(r0, k), T.vig(r1) - T.vig(r0), struct('n_perm', 99, 'seed', 1, 'n_boot', 0, ...
    'centre', false));
verifyEqual(tc, Tc.G(1:50), Rp.t, 'AbsTol', 1e-9);
% group x change: the Welch t of each subject's change, groups A and B
S.comparisons = struct('name', 'patient - control', 'A', {{'group', '==', 'patient'}}, ...
    'B', {{'group', '==', 'control'}}, 'pair_by', 'subject', 'change', {{{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, ...
    'covariates', {{}});
compute_NBS_analysis(S, D, 1, T, tc.TestData.nodes, tc.TestData.Gatlas, fullfile(out, 'change'), 'full');
Tg = readtable(fullfile(out, 'change', 'edges_patient_control_full.csv'), 'TextType', 'string');
[~, a] = ismember(Tg.region_a, lbl);  [~, b] = ismember(Tg.region_b, lbl);
[~, col] = ismember(sub2ind([n n], min(a, b), max(a, b)), iu);
k = col(1:50);
dY = Y(r1, k) - Y(r0, k);
isA = T.group(r1) == "patient";
Rc = perm_ancova_maxT(dY, isA, [], struct('n_perm', 99, 'seed', 1, 'n_boot', 0));
verifyEqual(tc, abs(Tg.G(1:50)), abs(Rc.t), 'AbsTol', 1e-9);
verifyEqual(tc, sign(Tg.G(1:50)), sign(mean(dY(isA, :), 1) - mean(dY(~isA, :), 1))');
verifyEqual(tc, Tg.mean_A(1:50), mean(dY(isA, :), 1)', 'AbsTol', 1e-12);   % the groups' mean changes
end

function test_group_matrices_paired_panels(tc)
% the group-matrix figure of paired and change comparisons: no error, a file
[D, T] = paired_synthetic(tc, 0.06);
S = tc.TestData.S;  S.figures = true;
S.comparisons = struct('name', {'T1 - T0', 'patient - control'}, 'A', {{'time', '==', 'T1'}, {'group', '==', 'patient'}}, ...
    'B', {{'time', '==', 'T0'}, {'group', '==', 'control'}}, 'pair_by', {'subject', 'subject'}, ...
    'change', {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, 'covariates', {{}, {}});
file = fullfile(tc.TestData.out, 'group_matrices_paired.png');
verifyWarningFree(tc, @() group_matrices(S, D, 1, T, tc.TestData.nodes, file));
verifyTrue(tc, isfile(file));
end

function test_group_matrices_without_the_measure(tc)
% recordings whose matrix is NaN, one in each group, are left out of the
% group-matrix figure (they would make both group means NaN and the colour
% scale invalid: "Error setting property 'CLim'"); with no recording left: no
% figure and a warning, no error
S = tc.TestData.S;  S.figures = true;
D = tc.TestData.D;  n = 68;
A = nan(n);  A(1:n + 1:end) = 0;
D.conn(1, :, :, 3) = A;  D.conn(1, :, :, 13) = A;
verifyEqual(tc, D.group([3 13])', [1 2]);
T = table(D.ids(:), string(S.groups(D.group))', 'VariableNames', {'ID', 'group'});
file = fullfile(tc.TestData.out, 'group_matrices_nan.png');
verifyWarningFree(tc, @() group_matrices(S, D, 1, T, tc.TestData.nodes, file));
verifyTrue(tc, isfile(file));
D.conn(:) = NaN;
file0 = fullfile(tc.TestData.out, 'group_matrices_all_nan.png');
verifyWarning(tc, @() group_matrices(S, D, 1, T, tc.TestData.nodes, file0), 'group_matrices:no_values');
verifyFalse(tc, isfile(file0));
end

function test_failure_summary_figures_apart(tc)
% the end of a run: figure steps that failed are listed after the others;
% when only figures failed, the run is not called "Done with errors"
F = ["eloreta_alpha_wpli, window_mean: group matrices figure", "CLim"; ...
     "PSD: PSD figures", "no axes"];
[head, lines, n_fig] = failure_summary(F, 12.34);
verifyEqual(tc, n_fig, 2);
verifySubstring(tc, head, 'Done in 12.3 min: every result written, but 2 figure step(s) failed');
verifyFalse(tc, contains(head, 'with errors'));
verifyEqual(tc, lines, ["eloreta_alpha_wpli, window_mean: group matrices figure (figure only): CLim"; ...
    "PSD: PSD figures (figure only): no axes"]);
F = [F; "eloreta_alpha_wpli: microfeatures_raw", "covariate missing"];
[head, lines, n_fig] = failure_summary(F, 5);
verifyEqual(tc, n_fig, 2);
verifyEqual(tc, head, 'Done with errors in 5.0 min: 3 step(s) failed (2 of them figures only)');
verifyEqual(tc, lines(1), "eloreta_alpha_wpli: microfeatures_raw: covariate missing");
[head, ~, n_fig] = failure_summary(F(3, :), 5);
verifyEqual(tc, n_fig, 0);
verifyEqual(tc, head, 'Done with errors in 5.0 min: 1 step(s) failed');
end

function test_nbs_figures(tc)
% with S.figures: the edge statistics and every component with p_both < alpha
S = tc.TestData.S;  D = tc.TestData.D;
S.figures = true;
S.nbs.perms = 200;
T = table(D.ids(:), string(S.groups(D.group))', 'VariableNames', {'ID', 'group'});
out = fullfile(tc.TestData.out, 'figures');
R = compute_NBS_analysis(S, D, 1, T, tc.TestData.nodes, tc.TestData.Gatlas, out, 'full');
verifyTrue(tc, isfile(fullfile(out, 'patient_control_full_edges.png')));
verifyNotEmpty(tc, dir(fullfile(out, 'patient_control_full_NBS_1_component_*.png')));
verifyTrue(tc, any(R.p_both < S.alpha));
end

function test_network_colours_and_legend(tc)
% one colour per network (the shipped table's columns, an alias beside its
% network, names the Yeo list does not know, more networks than the
% palette, any order or repeats); the legend under a figure: each
% network's full name, the edge key, the region key, the note, and the
% figure's content moved up, not covered, also where the screen keeps the
% figure from growing by the legend's height (Windows keeps a figure within
% the screen: on GitHub's runners, 1024 x 768, this one)
nodes = tc.TestData.nodes;
for c = ["rsn_yeo7", "rsn_lab"]
    u = unique(string(nodes.(c)));
    verifyEqual(tc, size(unique(network_colours(u), 'rows'), 1), numel(u), c);
end
[rgb, full] = network_colours(["DMN"; "SAL"; "VAN"; "Default"; "SomMot"; "Other"; "DMN"]);
verifyEqual(tc, rgb(1, :), rgb(7, :));
verifyEqual(tc, size(unique(rgb(1:6, :), 'rows'), 1), 6);
verifyEqual(tc, rgb(6, :), [150 150 150] / 255);
verifyEqual(tc, full([1 2 4]), ["Default mode"; "Salience / ventral attention"; "Default"]);
names = "net" + (1:30)';
c1 = network_colours(names);
verifyEqual(tc, size(unique(round(c1, 6), 'rows'), 1), 30);
p = randperm(RandStream('mrg32k3a', 'Seed', 1), 30);
verifyEqual(tc, network_colours(names(p)), c1(p, :));
fig = figure('Visible', 'off', 'Position', [50 50 990 700]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 1);
circular_graph(nexttile(tl), zeros(68), nodes, 'rsn_yeo7', 'weight');
ec = edge_colours();
lg = network_legend(fig, unique(string(nodes.rsn_yeo7), 'stable'), ...
    {ec.positive, 'stronger'; ec.negative, 'weaker'}, nodes, 'a note');
txt = string(get(findobj(lg, 'Type', 'text'), 'String'));
verifyTrue(tc, all(ismember(["DMN  Default mode", "VIS  Visual", "stronger", "weaker", "a note", ...
    "BSTS  bankssts", "periCAL  pericalcarine", "l. / r.  left / right hemisphere"], txt)));
H = lg.Position(4);
h = fig.Position(4);                                  % 700 + H, or less where the screen caps it
if ispc
    verifyLessThanOrEqual(tc, h, 700 + H + 1e-9);
    if h < 700 + H - 1e-9, log(tc, sprintf('figure capped by the screen: %g pixels high, not %g', h, 700 + H)); end
else
    verifyEqual(tc, h, 700 + H, 'AbsTol', 1e-9);
end
verifyEqual(tc, tl.Units, 'normalized');
verifyEqual(tc, tl.OuterPosition([2 4]) * h, [H h - H], 'AbsTol', 1e-6);   % above the legend, not under it
end

function test_figure_colours_match_the_legend(tc)
% what the connectogram draws is what the legend shows: each region's dot
% and arc in its network's colour, the legend's dots in the same colours,
% the edges in edge_colours' red and blue; Yeo's colours as published; the
% colours of other networks kept apart (CIELAB); blank and "other" names
% drawn as Other; edges that are not numbers left out; a legend without an
% edge key; a note wider than the figure broken into lines
nodes = tc.TestData.nodes;
yeo = ["VIS" "SMN" "DAN" "SAL" "LIM" "FPN" "DMN" "AUD" "Other"]';
verifyEqual(tc, round(255 * network_colours(yeo)), [120 18 134; 70 130 180; 0 118 14; 196 58 250; ...
    150 175 80; 230 148 34; 205 62 78; 0 160 160; 150 150 150]);
schaefer = ["VisCent" "VisPeri" "SomMotA" "SomMotB" "DorsAttnA" "DorsAttnB" "SalVentAttnA" "SalVentAttnB" ...
    "LimbicA" "LimbicB" "ContA" "ContB" "ContC" "DefaultA" "DefaultB" "DefaultC" "TempPar"]';
for names = {schaefer, "net" + (1:30)', [yeo; "X" + (1:10)']}
    L = lab_of(255 * network_colours(names{1}));
    d = sqrt(sum((permute(L, [1 3 2]) - permute(L, [3 1 2])) .^ 2, 3));
    d(1:size(d, 1) + 1:end) = Inf;
    verifyGreaterThan(tc, min(d(:)), 20, sprintf('%d names', numel(names{1})));
end
ec = edge_colours();
A = zeros(68);  A(1, 2) = 0.5;  A(3, 40) = -0.7;  A(5, 6) = NaN;
A = A + A';
fig = figure('Visible', 'off', 'Position', [50 50 660 700]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 1);
ax = nexttile(tl);
nodes2 = nodes;
lab = string(nodes2.rsn_yeo7);
lab(1) = missing;  lab(2) = "other";  lab(3) = "";
nodes2.rsn_yeo7 = lab;
circular_graph(ax, A, nodes2, 'rsn_yeo7', 'signed');
drawn = network_labels(lab);
verifyEqual(tc, drawn(1:3), ["Other"; "Other"; "Other"]);
dots = findobj(ax, 'Type', 'scatter');
verifyEqual(tc, dots.CData, network_colours(drawn), 'AbsTol', 1e-12);
lines = findobj(ax, 'Type', 'line');
arcs = lines(arrayfun(@(l) l.LineWidth == 3, lines));
verifyEqual(tc, unique(cell2mat(arrayfun(@(l) l.Color(1:3), arcs, 'UniformOutput', false)), 'rows'), ...
    unique(network_colours(drawn), 'rows'), 'AbsTol', 1e-12);
edges = lines(arrayfun(@(l) l.LineWidth ~= 3, lines));
verifyEqual(tc, numel(edges), 2);                       % the NaN edge is not drawn
verifyEqual(tc, sortrows(cell2mat(arrayfun(@(l) l.Color(1:3), edges, 'UniformOutput', false))), ...
    sortrows([ec.positive; ec.negative]), 'AbsTol', 1e-12);
for mode = ["signed", "weight"]                            % the brain views: every region keeps its
    fig3 = figure('Visible', 'off');                      % network's colour, whatever the edges' colours
    c3 = onCleanup(@() close(fig3));
    ax3 = axes(fig3);
    G = struct('vertices', [0 0 0; 1 0 0; 0 1 0; 0 0 1], 'faces', [1 2 3; 1 2 4; 1 3 4; 2 3 4]);
    xyz = [nodes2.x_mni, nodes2.y_mni, nodes2.z_mni];
    glass_brain(ax3, G, xyz, A, network_colours(drawn), 'top', char(mode));
    dots3 = findobj(ax3, 'Type', 'scatter');
    verifyEqual(tc, dots3.CData, network_colours(drawn), 'AbsTol', 1e-12, char(mode));
    if mode == "signed"
        e3 = findobj(ax3, 'Type', 'line');
        verifyEqual(tc, numel(e3), 2);                    % the NaN edge is not drawn
        verifyEqual(tc, sortrows(cell2mat(arrayfun(@(l) l.Color(1:3), e3, 'UniformOutput', false))), ...
            sortrows([ec.positive; ec.negative]), 'AbsTol', 1e-12);
    end
    clear c3
end
note = ['Each half of a circle is one hemisphere; its regions are grouped by their own network ' ...
    'and ordered front to back, so mirrored positions need not hold the same region.'];
note = [note ' ' note];                                 % longer than the figure is wide on any screen
nets = unique(drawn, 'stable');
lg = network_legend(fig, nets, {ec.positive, 'stronger'; ec.negative, 'weaker'}, nodes2, note);
marks = findobj(lg, 'Type', 'line', 'MarkerSize', 7);
verifyEqual(tc, sortrows(cell2mat(get(marks, 'MarkerFaceColor'))), sortrows(network_colours(nets)), 'AbsTol', 1e-12);
keys = findobj(lg, 'Type', 'line', 'LineWidth', 2.2);
verifyEqual(tc, sortrows(cell2mat(get(keys, 'Color'))), sortrows([ec.positive; ec.negative]), 'AbsTol', 1e-12);
t = findobj(lg, 'Type', 'text');
str = arrayfun(@(x) strjoin(string(x.String), ' '), t);
verifyTrue(tc, ismember("Other (no network)", str));
k = find(str == string(note));
verifyNumElements(tc, k, 1);
verifyGreaterThan(tc, numel(cellstr(t(k).String)), 1, sprintf(['not broken into lines (its Extent %s, ' ...
    'ScreenPixelsPerInch %g)'], mat2str(t(k).Extent), get(groot, 'ScreenPixelsPerInch')));
verifyLessThanOrEqual(tc, t(k).Extent(1) + t(k).Extent(3), 660);
fig2 = figure('Visible', 'off', 'Position', [50 50 400 300]);
c2 = onCleanup(@() close(fig2));
axes(fig2);
lg2 = network_legend(fig2, ["DMN"; "VIS"]);            % networks only: no edge key
verifyGreaterThan(tc, lg2.Position(4), 0);
verifyEqual(tc, fig2.Position(4), 300 + lg2.Position(4), 'AbsTol', 1e-9);
end

function test_edges_on_a_shared_scale(tc)
% with a shared scale (wmax), an edge half as strong as wmax is drawn
% thinner and lighter than with the panel's own scale, where it is the
% largest; larger than wmax: drawn as wmax; the connectograms and brain
% views alike
nodes = tc.TestData.nodes;
A = zeros(68);  A(1, 2) = 0.5;  A = A + A';
G = struct('vertices', [0 0 0; 1 0 0; 0 1 0; 0 0 1], 'faces', [1 2 3; 1 2 4; 1 3 4; 2 3 4]);
xyz = [nodes.x_mni, nodes.y_mni, nodes.z_mni];
fig = figure('Visible', 'off');
c = onCleanup(@() close(fig));
draw = {@(ax, varargin) circular_graph(ax, A, nodes, 'rsn_yeo7', 'weight', varargin{:}), ...
    @(ax, varargin) glass_brain(ax, G, xyz, A, network_colours(network_labels(nodes.rsn_yeo7)), 'top', ...
    'weight', varargin{:})};
for d = 1:2
    w = zeros(1, 3);  grey = w;
    scales = {{}, {1}, {0.25}};                             % own, shared (2 x the edge), below the edge
    for s = 1:3
        ax = axes(fig); %#ok<LAXES>
        draw{d}(ax, scales{s}{:});
        e = findobj(ax, 'Type', 'line');
        if d == 1, e = e([e.LineWidth] ~= 3); end          % not the network arcs
        verifyNumElements(tc, e, 1);
        w(s) = e.LineWidth;  grey(s) = e.Color(1);
        delete(ax);
    end
    verifyLessThan(tc, w(2), w(1));
    verifyGreaterThan(tc, grey(2), grey(1));               % lighter
    verifyEqual(tc, [w(3), grey(3)], [w(1), grey(1)], 'AbsTol', 1e-12);
end
end

%% Synthetic data
%% Small or unusual datasets
function test_temporal_channels_with_old_names(tc)
% T3 and T4 (kept by the 10-05 cap under these names) are temporal channels:
% the muscle index of a cap labelled T3/T4 is not NaN
opt = tc.TestData.S.iaf;
f = 1:0.25:45;  ff = 2:0.25:40;
L = {'Fp1', 'Fpz', 'Fp2', 'F3', 'Fz', 'F4', 'T3', 'T4', 'O1', 'Oz', 'O2', 'Pz'};
nc = numel(L);
q = struct('offset', ones(nc, 1), 'exponent', ones(nc, 1), 'alpha_cf', nan(nc, 1), 'alpha_pw', nan(nc, 1), ...
    'r2', ones(nc, 1));
iaf = struct('value', NaN, 'paf', NaN, 'cog', NaN, 'irasa', NaN, 'specparam', NaN, 'source', "", 'flag', "no peak");
R = struct('labels', {L}, 'iaf', iaf, 'freq', f, 'pow', single(repmat(10 ./ f, nc, 1)), 'freq_fit', ff, ...
    'aperiodic', single(repmat(10 ./ ff, nc, 1)), 'fooof', q);
[M, sets] = spectral_profile_summary(R, opt);
verifyEqual(tc, sets.temp, {'T3', 'T4'});
s = 10 ./ f;
verifyEqual(tc, M.hf_temporal, log10(sum(s(f >= 30 & f <= 45)) / sum(s(f >= 1 & f <= 45))), 'AbsTol', 1e-6);
end

function test_groups_from_the_start_of_the_ids(tc)
% S.group_column = '': the table gets a column group from the IDs, so that
% the comparisons can name the groups (without it, every family would stop
% on "Column group is not in the subject table")
d = tempname;  mkdir(d);  c = onCleanup(@() rmdir(d, 's'));
f = fullfile(d, 'subjects.csv');
writetable(table(["C047"; "P120"; "X001"], [35; 42; 30], 'VariableNames', {'Code', 'age'}), f);
S = tc.TestData.S;
S.subs_info = f;  S.id_column = 'Code';  S.group_column = '';  S.groups = {'C', 'P'};
S.spectral_profile = false;  S.iaf_used = false;
T = read_subject_table(S);
verifyEqual(tc, T.group(1:2), ["C"; "P"]);
verifyTrue(tc, ismissing(T.group(3)));
verifyEqual(tc, select_subjects(T, {'group', '==', 'P'}), [false; true; false]);
writetable(table(["C047"; "P120"], ["a"; "b"], 'VariableNames', {'Code', 'group'}), f);   % a column group of its own
verifyWarning(tc, @() read_subject_table(S), 'read_subject_table:group');
w = warning('off', 'read_subject_table:group');  cw = onCleanup(@() warning(w));
T = read_subject_table(S);
verifyEqual(tc, T.group, ["a"; "b"]);
end

function test_sample_sizes_are_reported(tc)
% 2 + 2 recordings: with a covariate the comparison and the correlations
% cannot be tested (rows of NaN, no correlation rows), and a warning names
% them. Without the covariate both can be tested. Recordings whose stage 1
% run_all reused (status "skipped (up to date)") count too, so statistics
% run after a reused stage 1 see them.
d = tempname;  mkdir(fullfile(d, 'Connectivity'));  c = onCleanup(@() rmdir(d, 's'));
writetable(table(["s1_rest.set"; "s2_rest.set"; "s3_rest.set"; "s4_rest.set"; "s5_rest.set"], ...
    ["ok"; "ok"; "skipped (up to date)"; "skipped (up to date)"; "failed"], 'VariableNames', {'file', 'status'}), ...
    fullfile(d, 'Connectivity', 'stage1_summary.csv'));                      % s3, s4: stage 1 reused
f = fullfile(d, 'subjects.csv');
writetable(table(["s1"; "s2"; "s3"; "s4"; "s5"], ["HV"; "HV"; "SZ"; "SZ"; "SZ"], [25; 27; 30; 37; 40], ...
    [15; 16; 13; 13; 12], 'VariableNames', {'ID', 'grp', 'Age', 'EDU'}), f);
S = tc.TestData.S;
S.results = d;  S.subs_info = f;  S.id_column = 'ID';  S.id_regexp = '^([^_]+)';
S.group_column = 'grp';  S.groups = {'HV', 'SZ'};  S.spectral_profile = false;  S.iaf_used = false;
S.comparisons = struct('name', 'SZ - HV', 'A', {{'grp', '==', 'SZ'}}, 'B', {{'grp', '==', 'HV'}});
S.covariates = {'Age'};
S.correlations = struct('name', {'Education', 'Symptoms'}, 'columns', {'^EDU$', '^PANSS'}, 'subjects', {{}, {}}, ...
    'covariates', {{'Age'}, {}}, 'zero_as_missing', {false, false});
S.covariate_sets = struct('name', {}, 'correlations', {}, 'covariates', {}, 'columns', {});
verifyWarning(tc, @() check_sample_sizes(S), 'run_statistics:sample_size');
w = warning('off', 'run_statistics:sample_size');  cw = onCleanup(@() warning(w));
[~, r] = evalc('check_sample_sizes(S)');
verifyEqual(tc, r.name', ["SZ - HV", "Education", "Symptoms"]);
verifyEqual(tc, r.n', ["2 + 2", "4", "0"]);                % s5 failed in stage 1: not counted
verifyEqual(tc, r.testable', [false, false, false]);
S.covariates = {};
S.correlations(1).covariates = {};
[~, r] = evalc('check_sample_sizes(S)');
verifyEqual(tc, r.testable', [true, true, false]);
verifyEqual(tc, r.needed(1:2)', [4, 4]);
end

function test_channel_sets_of_a_cap_with_other_names(tc)
% A cap whose channels have no 10-05 names (an ANT cap: Z1 ...
% RR14; EGI: E1 ... E256): matched by name, every posterior, frontal,
% frontopolar and temporal measure of the spectral profile would be NaN,
% and the IAF could not be found, so the sets are matched by position
% (cap_channels); a cap with 10-20 names is matched by name.
T = get_ftElec('ASA_10-05_343');
keep = {'Fp1', 'Fpz', 'Fp2', 'F3', 'Fz', 'F4', 'FT7', 'T7', 'T8', 'FT8', 'C3', 'Cz', 'C4', 'P3', 'Pz', 'P4', ...
    'PO7', 'PO8', 'O1', 'Oz', 'O2'};
[~, i] = ismember(keep, T.label);
names = cellstr("E" + (1:numel(keep)));
elec = struct('label', {names'}, 'unit', 'm', 'chanpos', T.chanpos(i, :) + [0.003 0 0]);   % 3 mm off
e = @(lab) names(cellfun(@(x) find(strcmp(keep, x)), lab));                % the E name of 10-05 names
% by name (any case, the spelling of the labels), the cap not used
verifyEqual(tc, cap_channels({'O1', 'Oz', 'O2', 'PO3'}, {'o1', 'Oz', 'X1'}, elec), {'o1', 'Oz'});
verifyEqual(tc, cap_channels({'O1', 'Oz'}, {'X1', 'X2'}, []), cell(1, 0));
% by position: each name's nearest channel within 20 mm, each channel once
[ch, how] = cap_channels({'O1', 'Oz', 'O2', 'T7', 'T3'}, names, elec);
verifyEqual(tc, ch, e({'O1', 'Oz', 'O2', 'T7'}));                         % T3: at T7, already taken
o1 = e({'O1'});
verifyTrue(tc, contains(how, [o1{1} ' for O1 (3 mm)']));
verifyEmpty(tc, cap_channels({'O1', 'Oz'}, names, elec, 2));               % farther than 2 mm
% the spectral profile's sets on that cap
opt = tc.TestData.S.iaf;
f = 1:0.25:45;  ff = 2:0.25:40;  nc = numel(names);
q = struct('offset', ones(nc, 1), 'exponent', ones(nc, 1), 'alpha_cf', nan(nc, 1), 'alpha_pw', nan(nc, 1), ...
    'r2', ones(nc, 1));
iaf = struct('value', NaN, 'paf', NaN, 'cog', NaN, 'irasa', NaN, 'specparam', NaN, 'source', "", 'flag', "no peak");
R = struct('labels', {names}, 'iaf', iaf, 'freq', f, 'pow', single(repmat(10 ./ f, nc, 1)), 'freq_fit', ff, ...
    'aperiodic', single(repmat(10 ./ ff, nc, 1)), 'fooof', q);
[~, sets0] = spectral_profile_summary(R, opt);                             % without the cap: by name, none
verifyEmpty(tc, [sets0.post, sets0.front, sets0.fp, sets0.temp]);
[M, sets] = spectral_profile_summary(R, opt, elec);
verifyEqual(tc, sort(sets.post), sort(e({'O1', 'Oz', 'O2', 'PO7', 'PO8', 'P3', 'Pz', 'P4'})));
verifyEqual(tc, sort(sets.front), sort(e({'F3', 'Fz', 'F4'})));
verifyEqual(tc, sort(sets.fp), sort(e({'Fp1', 'Fpz', 'Fp2'})));
verifyEqual(tc, sort(sets.temp), sort(e({'FT7', 'FT8', 'T7', 'T8'})));
verifyTrue(tc, all(isfinite([M.log_alpha_post, M.hf_temporal, M.eye_frontopolar, M.alpha_front_post])));
% S.iaf.channels on a cap file with other names: matched by position, once
d = tempname;  mkdir(d);  c = onCleanup(@() rmdir(d, 's'));
f1 = fullfile(d, 'cap_E21.csv');
writetable(table(string(names'), elec.chanpos(:, 1), elec.chanpos(:, 2), elec.chanpos(:, 3), ...
    'VariableNames', {'label', 'x', 'y', 'z'}), f1);
S = tc.TestData.S;  S.montages = {f1};
[~, S2] = evalc('setup_toolboxes(S)');
verifyEqual(tc, S2.iaf.channels(1:numel(S.iaf.channels)), cellstr(S.iaf.channels(:)'));   % the names kept
verifyEqual(tc, sort(S2.iaf.channels(numel(S.iaf.channels) + 1:end)), ...
    sort(e({'O1', 'Oz', 'O2', 'PO7', 'PO8', 'P3', 'Pz', 'P4'})));
[~, S3] = evalc('setup_toolboxes(S2)');
verifyEqual(tc, S3.iaf.channels, S2.iaf.channels);                          % once
% a cap file with 10-20 names: S.iaf unchanged (the keys of stage 1 too)
f2 = fullfile(d, 'cap_1020.csv');
writetable(table(string(keep'), elec.chanpos(:, 1), elec.chanpos(:, 2), elec.chanpos(:, 3), ...
    'VariableNames', {'label', 'x', 'y', 'z'}), f2);
S.montages = {f2};
[~, S4] = evalc('setup_toolboxes(S)');
verifyEqual(tc, S4.iaf, S.iaf);
end

function [D, T] = paired_synthetic(tc, effect)
% 10 subjects recorded twice (T0: recordings 1-10, T1: 11-20): T1 = T0 +
% noise, the DMN raised by EFFECT in T1; the first 5 subjects are
% patients; vig a covariate that changes; T: the rows of D's recordings,
% in D's order (as static_analysis passes them)
D = tc.TestData.D;
rs = RandStream('mrg32k3a', 'Seed', 21);
n = 68;  dmn = tc.TestData.dmn;
sym = @(A) triu(A, 1) + triu(A, 1).';
for r = 11:20
    W = squeeze(D.conn(1, :, :, r - 10)) + sym(0.02 * randn(rs, n));
    W(dmn, dmn) = W(dmn, dmn) + effect;
    W(1:n + 1:end) = 0;
    D.conn(1, :, :, r) = W;
end
subj = "S" + compose("%02d", [1:10, 1:10]');
time = [repmat("T0", 10, 1); repmat("T1", 10, 1)];
grp = repmat([repmat("patient", 5, 1); repmat("control", 5, 1)], 2, 1);
vig = 30 + randn(rs, 20, 1);
T = table(D.ids(:), subj, time, grp, vig, 'VariableNames', {'ID', 'subject', 'time', 'group', 'vig'});
D.group = 1 + double(grp == "patient");
end

function D = synthetic(labels, dmn, effect, seed)
% 10 + 10 recordings; connectivity = a common pattern + a recording's own
% pattern (so recordings differ and are identifiable) + edge noise; the
% second group's DMN edges raised by EFFECT; halves = the matrix plus
% independent noise each
rs = RandStream('mrg32k3a', 'Seed', seed);
n = numel(labels);  nr = 20;
sym = @(A) triu(A, 1) + triu(A, 1).';
base = sym(0.3 + 0.05 * randn(rs, n));
conn = zeros(1, n, n, nr);  halves = zeros(2, 1, n, n, nr);
for r = 1:nr
    own = sym(0.04 * randn(rs, n)) + 0.01 * randn(rs);       % pattern and overall level
    W = base + own;
    if r > nr / 2, W(dmn, dmn) = W(dmn, dmn) + effect; end
    W(1:n + 1:end) = 0;
    conn(1, :, :, r) = W;
    for h = 1:2
        H = W + sym(0.01 * randn(rs, n));
        H(1:n + 1:end) = 0;
        halves(h, 1, :, :, r) = H;
    end
end
power = 10 .^ (1 + 0.2 * randn(rs, n, nr));
D = struct('ids', "sub-" + compose("%02d", (1:nr)'), 'group', [ones(nr / 2, 1); 2 * ones(nr / 2, 1)], ...
    'measures', {{'wpli'}}, 'conn', conn, 'halves', halves, 'power', power, ...
    'power_halves', permute(cat(3, power, power .* 1.01), [1 3 2]), 'roi_labels', {labels}, ...
    'band_hz', repmat([7 13], nr, 1));
end

function L = lab_of(rgb)
% CIELAB (D65) of sRGB rows 0-255, written out here (not network_colours')
c = rgb / 255;
lin = c <= 0.04045;
c(lin) = c(lin) / 12.92;
c(~lin) = ((c(~lin) + 0.055) / 1.055) .^ 2.4;
M = [0.4124 0.3576 0.1805; 0.2126 0.7152 0.0722; 0.0193 0.1192 0.9505];
xyz = (M * c')' ./ [0.95047 1 1.08883];
f = nthroot(xyz, 3);
small = xyz <= (6 / 29) ^ 3;
f(small) = xyz(small) * (29 / 6) ^ 2 / 3 + 4 / 29;
L = [116 * f(:, 2) - 16, 500 * (f(:, 1) - f(:, 2)), 200 * (f(:, 2) - f(:, 3))];
end

function test_spectral_profile_summary(tc)
% spectral measures from known spectra: a 1/f background, an alpha peak on
% the posterior channels of the first recording; the second recording lacks
% Fp1 (sets: the channels every recording has) and has no IAF (IAF_cov: the
% CoG; IAF band measures NaN)
opt = tc.TestData.S.iaf;                             % posterior O1 Oz O2 ... Pz; search 7-13 Hz; IAF band +/- 2 Hz
f = 1:0.25:45;  ff = 2:0.25:40;
bg = @(x) 10 ./ x;
pk = @(x) 2 * exp(-(x - 10) .^ 2 / 2);
labs1 = {'Fp1', 'Fpz', 'Fp2', 'F3', 'Fz', 'F4', 'T7', 'T8', 'O1', 'Oz', 'O2', 'Pz'};
labs = {labs1, labs1(2:end)};
iaf = {struct('value', 10, 'paf', 10, 'cog', 10.1, 'irasa', 10.05, 'specparam', 9.95, 'source', "paf", 'flag', ""), ...
       struct('value', NaN, 'paf', NaN, 'cog', 9, 'irasa', NaN, 'specparam', NaN, 'source', "", 'flag', "no peak")};
for i = 1:2
    L = labs{i};  nc = numel(L);
    post = ismember(L, opt.channels);  fp = ismember(L, {'Fpz', 'Fp2'});
    P = repmat(bg(f), nc, 1);
    P(fp, :) = 4 * P(fp, :);                          % eyes: 4 times the power at Fpz and Fp2
    if i == 1, P(post, :) = P(post, :) + pk(f); end
    A = repmat(bg(ff), nc, 1);
    A(fp, :) = 4 * A(fp, :);
    q = struct('offset', ones(nc, 1), 'exponent', 1 + 0.1 * (1:nc)' + (i == 2) * 0.1, 'alpha_cf', nan(nc, 1), ...
        'alpha_pw', nan(nc, 1), 'r2', 0.9 * ones(nc, 1));
    if i == 1
        q.alpha_pw(post) = [0.4; 0.6; NaN; 0.8];  q.alpha_cf(post) = [10; 10.2; NaN; 9.8];
    end
    R(i) = struct('labels', {L}, 'iaf', iaf{i}, 'freq', f, 'pow', single(P), 'freq_fit', ff, ...
        'aperiodic', single(A), 'fooof', q); %#ok<AGROW>
end
[M, sets] = spectral_profile_summary(R, opt);
verifyEqual(tc, sets.post, {'O1', 'Oz', 'O2', 'Pz'});
verifyEqual(tc, sets.fp, {'Fpz', 'Fp2'});
verifyEqual(tc, M.alpha_pw_post, [0.5; 0]);                 % median with 0 for a channel without a peak
verifyEqual(tc, M.alpha_peak_share, [0.75; 0]);
verifyEqual(tc, M.alpha_cf_post, [10; NaN]);
verifyEqual(tc, M.alpha_front_post, [-0.5; 0]);
verifyEqual(tc, M.exponent_all, [1.7; 1.7], 'AbsTol', 1e-12);   % Fp1 (only in the first) left out
in = @(x, a, b) x >= a & x <= b;
s1 = bg(ff) + pk(ff);
verifyEqual(tc, M.purity_fixed, [sum(pk(ff(in(ff, 7, 13)))) / sum(s1(in(ff, 7, 13))); 0], 'RelTol', 1e-5);
verifyEqual(tc, M.purity_iaf(1), sum(pk(ff(in(ff, 8, 12)))) / sum(s1(in(ff, 8, 12))), 'RelTol', 1e-5);
verifyEqual(tc, M.capture_fixed(1), sum(pk(ff(in(ff, 7, 13)))) / sum(pk(ff(in(ff, 5, 15)))), 'RelTol', 1e-5);
verifyTrue(tc, isnan(M.capture_fixed(2)) && isnan(M.purity_iaf(2)));
s2 = bg(f);
verifyEqual(tc, M.rel_alpha_post(2), sum(s2(in(f, 7, 13))) / sum(s2(in(f, 1, 45))), 'RelTol', 1e-5);
verifyEqual(tc, M.theta_alpha_post(2), log10(sum(s2(f >= 4 & f < 7)) / sum(s2(in(f, 7, 13)))), 'AbsTol', 1e-6);
verifyEqual(tc, M.hf_temporal(2), log10(sum(s2(in(f, 30, 45))) / sum(s2(in(f, 1, 45)))), 'AbsTol', 1e-6);
verifyEqual(tc, M.eye_frontopolar, log10([4; 4]), 'AbsTol', 1e-6);
verifyEqual(tc, [M.IAF, M.IAF_cov, M.IAF_CoG], [10 10 10.1; NaN 9 9]);
verifyEqual(tc, M.IAF_flag, ["", "no peak"]');
end
