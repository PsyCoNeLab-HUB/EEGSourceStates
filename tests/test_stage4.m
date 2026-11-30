function tests = test_stage4
%TEST_STAGE4 Tests of stage 4 (statistics).
%   From the pipeline folder:  results = runtests('tests');  table(results)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.S = setup_toolboxes(dev_settings());
tc.TestData.tmp = tempname;
mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
rmdir(tc.TestData.tmp, 's');
end

function [S, F, T] = simulated_study(tc, n, seed)
% n controls + n patients; a group difference planted in state 1 (patients
% +1.5 SD) and a correlation in patients between state 2 and a symptom
% score; age related to every feature in both groups.
rng(seed);
S = tc.TestData.S;
ids = [compose("CTRL_%03d", (1:n)'); compose("CASE_%03d", (1:n)')];
grp = [repmat("control", n, 1); repmat("patient", n, 1)];
age = 25 + 4 * randn(2 * n, 1);
score = [nan(n, 1); 20 + 5 * randn(n, 1)];
sex = repmat(["men"; "women"], n, 1);
T = table(ids, grp, age, sex, score, score + randn(2 * n, 1), 'VariableNames', ...
    {'ID', 'group', 'age', 'sex', 'PSYRATS_AudHall_Scale', 'MCCB_OVERALL_TSCR'});
S.subs_info = fullfile(tc.TestData.tmp, sprintf('table_%d.csv', seed));
writetable(T, S.subs_info);
S.n_perm = 2000;
S.figures = false;
S.covariate_sets = S.covariate_sets([]);
rows = {};
for i = 1:2 * n
    v = randn(1, 3) + 0.05 * (age(i) - 25);
    if grp(i) == "patient", v(1) = v(1) + 1.5; v(2) = v(2) + 0.5 * (score(i) - 20); end
    for k = 1:3
        rows(end + 1, :) = {ids(i), "Coverage", k, v(k)}; %#ok<AGROW>
    end
end
F = cell2table(rows, 'VariableNames', {'id', 'feature', 'state', 'value'});
F.id = string(F.id);  F.feature = string(F.feature);
end

function [S, F, T] = paired_study(tc, n, seed)
% n patients and n controls (P01.., C01..), each recorded at T0 and T1
% (IDs <subject>_<time>): a subject's own level (SD 1) plus noise (SD
% 0.5); state 1 raised at T1 in everyone (+0.8), state 2 raised at T1 in
% the patients only (+1.0); age constant within a subject, vig changing
rng(seed);
S = tc.TestData.S;
subj = [compose("P%02d", (1:n)'); compose("C%02d", (1:n)')];
grp = [repmat("patient", n, 1); repmat("control", n, 1)];
ids = [subj + "_T0"; subj + "_T1"];
time = [repmat("T0", 2 * n, 1); repmat("T1", 2 * n, 1)];
age = 25 + 4 * randn(2 * n, 1);
T = table(ids, [subj; subj], time, [grp; grp], [age; age], 30 + randn(4 * n, 1), 'VariableNames', ...
    {'ID', 'subject', 'time', 'group', 'age', 'vig'});
S.subs_info = fullfile(tc.TestData.tmp, sprintf('paired_%d.csv', seed));
writetable(T, S.subs_info);
S.id_regexp = '';
S.n_perm = 2000;
S.figures = false;
S.covariates = {};
S.correlations = S.correlations([]);  S.covariate_sets = S.covariate_sets([]);
S.comparisons = struct('name', {'T1 - T0', 'patient - control', 'patient - control at T0'}, ...
    'A', {{'time', '==', 'T1'}, {'group', '==', 'patient'}, {'group', '==', 'patient'; 'time', '==', 'T0'}}, ...
    'B', {{'time', '==', 'T0'}, {'group', '==', 'control'}, {'group', '==', 'control'; 'time', '==', 'T0'}}, ...
    'pair_by', {'subject', 'subject', ''}, 'change', {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}, {}}, ...
    'covariates', {{}, {}, {}});
base = randn(2 * n, 3);
rows = {};
for i = 1:4 * n
    s = mod(i - 1, 2 * n) + 1;
    v = base(s, :) + 0.5 * randn(1, 3);
    if time(i) == "T1"
        v(1) = v(1) + 0.8;
        if grp(s) == "patient", v(2) = v(2) + 1.0; end
    end
    for k = 1:3, rows(end + 1, :) = {ids(i), "Coverage", k, v(k)}; end %#ok<AGROW>
end
F = cell2table(rows, 'VariableNames', {'id', 'feature', 'state', 'value'});
F.id = string(F.id);  F.feature = string(F.feature);
end

function test_paired_and_change_comparisons_find_planted_effects(tc)
% a paired comparison (pair_by) finds the change of every subject (state
% 1) by sign flips, with g = g_av and d_z as computed by hand; a group x
% change comparison finds the change of the patients only (state 2); a
% group comparison at T0 finds nothing and has no d_z; a subject without
% its T1 recording is left out of the pairs (named)
[S, F] = paired_study(tc, 12, 6);
F(F.id == "P01_T1", :) = [];
txt = evalc('G = permu_ttest_permu_corr_BNS(S, F, ''pr'', fullfile(tc.TestData.tmp, ''out_paired''));');
verifySubstring(tc, txt, 'T1 - T0: 1 subject(s) without a recording on both sides, left out: P01');
P = G(G.Comparison == "T1 - T0", :);
verifyEqual(tc, P.N_A, repmat(23, 3, 1));
verifyEqual(tc, P.N_B, repmat(23, 3, 1));
verifyTrue(tc, all(startsWith(P.StatisticalTest, "paired t, sign flips")));
verifyLessThan(tc, P.p_maxT(1), 0.01);
verifyGreaterThan(tc, P.g(1), 0.4);
% g_av and d_z by hand (state 1)
v = F(F.state == 1, :);
subj = extractBefore(v.id, "_");
s1 = v(endsWith(v.id, "_T1"), :);  s0 = v(endsWith(v.id, "_T0"), :);
[~, i1, i0] = intersect(extractBefore(s1.id, "_"), extractBefore(s0.id, "_"));
a = s1.value(i1);  b = s0.value(i0);  d = a - b;  m = numel(d);
J = exp(gammaln((m - 1) / 2) - log(sqrt((m - 1) / 2)) - gammaln((m - 2) / 2));
verifyEqual(tc, P.g(1), J * mean(d) / sqrt((var(a) + var(b)) / 2), 'AbsTol', 1e-10);
verifyEqual(tc, P.d_z(1), mean(d) / std(d), 'AbsTol', 1e-10);
verifyEqual(tc, P.diff(1), mean(d), 'AbsTol', 1e-12);
verifyEqual(tc, P.mean_A(1), mean(a), 'AbsTol', 1e-12);       % A = T1
[~, ~, ~, st] = ttest(a, b);
verifyEqual(tc, P.t(1), st.tstat, 'AbsTol', 1e-10);
verifyNotEmpty(tc, subj);
C = G(G.Comparison == "patient - control", :);
verifyTrue(tc, all(startsWith(C.StatisticalTest, "change (")));
verifyLessThan(tc, C.p_maxT(2), 0.05);
verifyGreaterThan(tc, C.p_unc(1), 0.05);
v = F(F.state == 2, :);                                         % the Welch t of the changes, by hand
sub = [compose("P%02d", (2:12)'); compose("C%02d", (1:12)')];
ch = arrayfun(@(x) v.value(v.id == x + "_T1") - v.value(v.id == x + "_T0"), sub);
[~, ~, ~, st] = ttest2(ch(1:11), ch(12:end), 'Vartype', 'unequal');
verifyEqual(tc, C.t(2), st.tstat, 'AbsTol', 1e-10);
verifyEqual(tc, C.N_A, repmat(11, 3, 1));                       % P01 has no change
verifyEqual(tc, C.N_B, repmat(12, 3, 1));
verifyTrue(tc, all(isnan(C.d_z)));
B = G(G.Comparison == "patient - control at T0", :);
verifyTrue(tc, all(isnan(B.d_z)));
verifyGreaterThan(tc, min(B.p_maxT), 0.05);
end

function test_paired_comparison_with_a_changing_covariate(tc)
% a covariate that changes between the two recordings enters as its
% uncentred change (named '<name> (change)'), the test labelled
% approximate; one constant within subjects (age) enters as its value; the
% intercept's t equals fitlm's
[S, F, T] = paired_study(tc, 12, 4);
S.comparisons(1).covariates = {'vig', 'age'};
S.comparisons = S.comparisons(1);
G = permu_ttest_permu_corr_BNS(S, F, 'pc', fullfile(tc.TestData.tmp, 'out_paired_cov'));
verifyTrue(tc, all(contains(G.StatisticalTest, "vig (change)")));
verifyTrue(tc, all(contains(G.StatisticalTest, "approximate")));
v = F(F.state == 2, :);
[~, r1] = ismember(T.subject + "_T1", v.id);  [~, r0] = ismember(T.subject + "_T0", v.id);
r1 = r1(1:24);  r0 = r0(1:24);
d = v.value(r1) - v.value(r0);
dv = T.vig(25:48) - T.vig(1:24);
ag = T.age(1:24) - mean(T.age(1:24));
M = fitlm([dv, ag], d);
verifyEqual(tc, G.t(G.state == 2), M.Coefficients.tStat(1), 'AbsTol', 1e-9);
verifyEqual(tc, G.diff(G.state == 2), M.Coefficients.Estimate(1), 'AbsTol', 1e-12);
verifyEqual(tc, G.df(G.state == 2), 21);
end

function test_paired_comparison_errors(tc)
% a subject with two recordings on one side, recordings in both A and B,
% a subject in both groups of a change comparison: errors before any test
[S, F] = paired_study(tc, 6, 5);
out = fullfile(tc.TestData.tmp, 'out_paired_err');
S1 = S;  S1.comparisons = S.comparisons(1);
S1.comparisons.A = {'group', '==', 'patient'};  S1.comparisons.B = {'group', '==', 'control'};
verifyError(tc, @() permu_ttest_permu_corr_BNS(S1, F, 'e1', out), 'comparison_units:duplicate');
S1.comparisons.A = {'group', '==', 'patient'};  S1.comparisons.B = {'time', '==', 'T0'};
verifyError(tc, @() permu_ttest_permu_corr_BNS(S1, F, 'e2', out), 'comparison_units:both');
S2 = S;  S2.comparisons = S.comparisons(2);
S2.comparisons.B = {'age', '>', 0};
verifyError(tc, @() permu_ttest_permu_corr_BNS(S2, F, 'e3', out), 'comparison_units:groups');
end

function test_runs_without_a_subject_table(tc)
% S.subs_info = '': the table built from the file names (S.id_fields, the
% groups from the start of the IDs) gives the same results as the same
% table written out
[S, F, T] = paired_study(tc, 8, 6);
T.group = extractBefore(T.subject, 2);                       % P or C, as the start of the IDs
S.groups = {'C', 'P'};
writetable(T, S.subs_info);
S.comparisons(2).A = {'group', '==', 'P'};  S.comparisons(2).B = {'group', '==', 'C'};
S.comparisons = S.comparisons(1:2);
d = fullfile(tc.TestData.tmp, 'no_table_data');
mkdir(d);
for id = T.ID', writelines("x", fullfile(d, id + ".set")); end
S.data = d;  S.file_pattern = {'*.set'};
G1 = permu_ttest_permu_corr_BNS(S, F, 'nt', fullfile(tc.TestData.tmp, 'out_with_table'));
S2 = S;  S2.subs_info = '';
S2.id_fields = '(?<subject>[PC]\d+)_(?<time>T\d)';
S2 = check_settings(S2);
T2 = read_subject_table(S2);
verifyEqual(tc, sort(T2.ID), sort(T.ID));
verifyTrue(tc, all(ismember(["ID", "subject", "time", "group"], string(T2.Properties.VariableNames))));
verifyEqual(tc, T2.group(T2.ID == "P03_T1"), "P");
G2 = permu_ttest_permu_corr_BNS(S2, F, 'nt', fullfile(tc.TestData.tmp, 'out_without_table'));
verifyEqual(tc, G2(:, {'Comparison', 'state', 'N_A', 'N_B', 'StatisticalTest'}), G1(:, {'Comparison', 'state', 'N_A', 'N_B', 'StatisticalTest'}));
verifyEqual(tc, [G2.t, G2.p_unc, G2.p_maxT, G2.g], [G1.t, G1.p_unc, G1.p_maxT, G1.g], 'AbsTol', 1e-12);
[txt, r] = evalc('check_subject_table(S2)');
verifySubstring(tc, txt, 'none (S.subs_info is empty): built from the recordings');
verifyEqual(tc, r.sizes.n', ["16 pairs", "8 + 8"]);
end

function test_one_row_per_subject_gives_the_same_statistics(tc)
% a subject table with one row per subject and the changing covariate per
% time point ("vig T0", "vig T1"; S.table_id_field, S.wide_by) gives the
% same statistics as the table with one row per recording: paired, group x
% change and group comparisons, with the changing covariate
[S, F, T] = paired_study(tc, 8, 9);
S.comparisons(1).covariates = {'vig'};
d = fullfile(tc.TestData.tmp, 'subject_rows_data');
mkdir(d);
for id = T.ID', writelines("x", fullfile(d, id + ".set")); end
S.data = d;  S.file_pattern = {'*.set'};
G1 = permu_ttest_permu_corr_BNS(S, F, 'sr', fullfile(tc.TestData.tmp, 'out_long'));
t0 = T(T.time == "T0", :);  t1 = T(T.time == "T1", :);
[~, k] = ismember(t0.subject, t1.subject);
W = table(t0.subject, t0.group, t0.age, t0.vig, t1.vig(k), 'VariableNames', {'ID', 'group', 'age', 'vig T0', 'vig T1'});
W = W([2:end, 1], :);                                       % another row order
S2 = S;
S2.subs_info = fullfile(tc.TestData.tmp, 'subject_rows.csv');
writetable(W, S2.subs_info);
S2.id_fields = '(?<subject>[PC]\d+)_(?<time>T\d)';
S2.table_id_field = 'subject';  S2.wide_by = 'time';
S2 = check_settings(S2);
R = read_subject_table(S2);
cols = {'ID', 'subject', 'time', 'group', 'age', 'vig'};
A = sortrows(R(:, cols), 'ID');  A.Properties.UserData = [];
verifyEqual(tc, A, sortrows(T(:, cols), 'ID'), 'AbsTol', 1e-12);
G2 = permu_ttest_permu_corr_BNS(S2, F, 'sr', fullfile(tc.TestData.tmp, 'out_wide'));
verifyEqual(tc, G2(:, {'Comparison', 'state', 'N_A', 'N_B', 'StatisticalTest'}), ...
    G1(:, {'Comparison', 'state', 'N_A', 'N_B', 'StatisticalTest'}));
verifyEqual(tc, [G2.t, G2.p_unc, G2.p_maxT, G2.g], [G1.t, G1.p_unc, G1.p_maxT, G1.g], 'AbsTol', 1e-12);
verifyTrue(tc, any(contains(G2.StatisticalTest, "vig (change)")));
end

function test_exchangeability_blocks_in_the_family_test(tc)
% S.exchangeability_blocks: permutations within the blocks and a variance
% group per group x block, as perm_ancova_maxT with blocks (validated
% against PALM -eb -vg): the same G; a recording without a block: error
[S, F, T] = paired_study(tc, 12, 7);
T.site = repmat(["a"; "b"], height(T) / 2, 1);
writetable(T, S.subs_info);
S.exchangeability_blocks = 'site';
S.comparisons = S.comparisons(3);
G = permu_ttest_permu_corr_BNS(S, F, 'eb', fullfile(tc.TestData.tmp, 'out_blocks'));
verifyTrue(tc, all(contains(G.StatisticalTest, "variance groups: group x site")));
t0 = T(T.time == "T0", :);
Y = nan(height(t0), 3);
for k = 1:3
    v = F(F.state == k, :);
    [~, r] = ismember(t0.ID, v.id);
    Y(:, k) = v.value(r);
end
R = perm_ancova_maxT(Y, t0.group == "control", [], struct('n_perm', 99, 'seed', 1, 'n_boot', 0, ...
    'blocks', double(t0.site == "b") + 1));
verifyEqual(tc, abs(G.t), abs(R.t), 'AbsTol', 1e-10);
T.site(3) = "";
writetable(T, S.subs_info);
verifyError(tc, @() permu_ttest_permu_corr_BNS(S, F, 'eb2', fullfile(tc.TestData.tmp, 'out_blocks2')), ...
    'comparison_units:blocks');
end

function test_sample_sizes_of_paired_comparisons(tc)
% the pairs of a paired comparison; with 5 pairs no p can be below 0.05: a
% warning; a group comparison with two recordings per subject: a warning
% from the table check
[S, ~, T] = paired_study(tc, 5, 8);
S.spectral_profile = false;  S.iaf_used = false;
S.comparisons = S.comparisons(1);
S.comparisons.A = {'time', '==', 'T1'; 'group', '==', 'patient'};
S.comparisons.B = {'time', '==', 'T0'; 'group', '==', 'patient'};
verifyWarning(tc, @() sizes_quietly(S, T.ID), 'run_statistics:paired_draws');
w = warning('off', 'run_statistics:paired_draws');  cw = onCleanup(@() warning(w));
[txt, r] = evalc('check_sample_sizes(S, T.ID)');
verifyEqual(tc, r.n, "5 pairs");
verifySubstring(tc, txt, 'all 2^5 = 32 sign patterns are drawn (exact test)');
S2 = S;
S2.comparisons(2) = struct('name', 'patient - control', 'A', {{'group', '==', 'patient'}}, ...
    'B', {{'group', '==', 'control'}}, 'pair_by', '', 'change', {{}}, 'covariates', {{}});
d = fullfile(tc.TestData.tmp, 'paired_sizes_data');
mkdir(d);
for id = T.ID', writelines("x", fullfile(d, id + ".set")); end
S2.data = d;  S2.file_pattern = {'*.set'};
verifyWarning(tc, @() preflight_quietly(S2), 'check_subject_table:same_subject');
end

function test_group_comparison_and_correlation_find_planted_effects(tc)
[S, F] = simulated_study(tc, 20, 7);
out = fullfile(tc.TestData.tmp, 'out1');
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'test', out);
verifyLessThan(tc, G.p_maxT(G.state == 1), 0.01);
verifyGreaterThan(tc, min(G.p_unc(G.state > 1)), 0.01);
verifyGreaterThan(tc, G.g(G.state == 1), 0.8);                 % patients - controls, positive
c = C(C.Scale == "PSYRATS_AudHall_Scale" & C.state == 2, :);
verifyGreaterThan(tc, c.r, 0.5);
verifyLessThan(tc, c.p_unc, 0.01);
verifyEqual(tc, unique(c.n), 20);                              % patients only
verifyTrue(tc, isfile(fullfile(out, 'test_group_comparison.csv')) && isfile(fullfile(out, 'test_correlations.csv')));
end

function test_figures_colour_groups_and_show_every_comparison(tc)
% box plots: each group in its colour; scatter plots: one panel per
% comparison (here patients - controls and the older and younger patients)
[S, F] = simulated_study(tc, 20, 7);
S.figures = true;
S.comparisons(2) = struct('name', 'patient older - patient younger', 'A', {{'group', '==', 'patient'; 'age', '>', 25}}, ...
    'B', {{'group', '==', 'patient'; 'age', '<=', 25}});
out = fullfile(tc.TestData.tmp, 'out_fig');
permu_ttest_permu_corr_BNS(S, F, 'fig', out);
box = fullfile(out, 'figures', 'fig_patient_Control_Coverage_s1.png');   % as makeValidName writes "patient - control" (case matters on Linux)
sc = fullfile(out, 'figures', 'fig_Psychopathology_Coverage_PSYRATS_AudHall_Scale_s2.png');   % the correlation set in the name
verifyTrue(tc, isfile(box));
verifyTrue(tc, isfile(sc));
img = double(imread(box));
near = @(c) any(all(abs(img - reshape(c, 1, 1, 3)) < 30, 3), 'all');
verifyTrue(tc, near([213 94 0]) && near([0 114 178]));        % each group in its colour
s = imfinfo(sc);
verifyGreaterThan(tc, s.Width, 1.5 * s.Height);               % two panels side by side
T = readtable(S.subs_info, 'TextType', 'string');             % controls scored 0, not missing:
T.PSYRATS_AudHall_Scale(T.group == "control") = 0;                % no spread, so not drawn
writetable(T, S.subs_info);
out0 = fullfile(tc.TestData.tmp, 'out_fig0');
permu_ttest_permu_corr_BNS(S, F, 'fig', out0);
img = double(imread(fullfile(out0, 'figures', 'fig_Psychopathology_Coverage_PSYRATS_AudHall_Scale_s2.png')));
near = @(c) any(all(abs(img - reshape(c, 1, 1, 3)) < 30, 3), 'all');
verifyTrue(tc, near([213 94 0]) && ~near([0 114 178]));
end

function test_figures_show_what_was_tested(tc)
% scatter plots: each group's points adjusted as tested (their r is the
% r in the legend), each group's own partial r and p in the legend (that of
% partialcorr on the group alone), the tested subjects' r and family-wise p
% those of the table, the BNS in the title; box plots: the n of the units
% tested (a patient without age is left out, as by the test); paired: g_av
% and d_z; group x change: the groups named from 'A - B (change ...)'
[S, F, T] = simulated_study(tc, 20, 7);
S.figures = true;  S.alpha = 1;
S.correlations = S.correlations(2);  S.correlations.columns = '^PSYRATS_AudHall_Scale$';
S.comparisons(2) = struct('name', 'patient older - patient younger', 'A', {{'group', '==', 'patient'; 'age', '>', 25}}, ...
    'B', {{'group', '==', 'patient'; 'age', '<=', 25}});
T.age(find(T.group == "patient", 1)) = NaN;          % one patient without age
writetable(T, S.subs_info);
[G, C, H] = permu_ttest_permu_corr_BNS(S, F, 'what', fullfile(tc.TestData.tmp, 'out_what'));
cleanup = onCleanup(@() close([H.figure]));
i = find(C.Scale == "PSYRATS_AudHall_Scale" & C.state == 2);
h = H([H.file] == string(family_figure_name(C, i)));
tl = findobj(h.figure, 'Type', 'tiledlayout');
verifySubstring(tc, string(tl.Title.String), "BNS 2");
verifyFalse(tc, contains(lower(strjoin(string(tl.Title.String))), "state"));
ax = findobj(tl, 'Type', 'axes');
ax = ax(arrayfun(@(a) string(a.Title.String) == "patient older - patient younger", ax));
lg = string(ax.Legend.String);
verifyNumElements(tc, lg, 3);                       % older, younger, and the tested patients (dashed)
y = F.value(F.feature == "Coverage" & F.state == 2);
[~, r] = ismember(T.ID, F.id(F.feature == "Coverage" & F.state == 2));
y = y(r);
for e = 1:2                                         % each group: drawn r = legend r = partialcorr
    o = ax.Legend.PlotChildren(e);
    shown = str2double(regexp(lg(e), '(?<=r = )-?[0-9.]+', 'match', 'once'));
    verifyEqual(tc, corr(o.XData(:), o.YData(:)), shown, 'AbsTol', 0.006);
    if e == 1, m = T.group == "patient" & T.age > 25; else, m = T.group == "patient" & T.age <= 25; end
    verifyEqual(tc, partialcorr(T.PSYRATS_AudHall_Scale(m), y(m), T.age(m)), shown, 'AbsTol', 0.006);
    verifySubstring(tc, lg(e), "partial r");
    verifySubstring(tc, lg(e), ", p = ");
end
verifySubstring(tc, lg(3), sprintf('partial r = %.2f', C.r(i)));
verifySubstring(tc, lg(3), sprintf('family-wise p = %.4f', C.p_maxT_family(i)));
verifySubstring(tc, lg(3), sprintf('(n = %d)', C.n(i)));
k = find(G.Comparison == "patient - control" & G.state == 1);
h = H([H.file] == string(family_figure_name(G, k)));
ax = findobj(h.figure, 'Type', 'axes');
verifyEqual(tc, string(ax.XTickLabel(:))', ["patient (n = " + G.N_A(k) + ")", "control (n = " + G.N_B(k) + ")"]);
verifyEqual(tc, G.N_A(k), 19);                      % the patient without age left out
verifySubstring(tc, strjoin(string(ax.Subtitle.String)), "adjusted g");
[S, F] = paired_study(tc, 8, 3);
S.figures = true;  S.alpha = 1;
S.comparisons(2).name = 'patient - control (change T1 - T0)';
[~, ~, ~, H] = evalc('permu_ttest_permu_corr_BNS(S, F, ''pf'', fullfile(tc.TestData.tmp, ''out_paired_fig''))');
cleanup2 = onCleanup(@() close([H.figure]));
h = H(startsWith([H.file], "pf_T1_T0_"));
verifySubstring(tc, strjoin(string(findobj(h(1).figure, 'Type', 'axes').Subtitle.String)), "g_av");
verifySubstring(tc, strjoin(string(findobj(h(1).figure, 'Type', 'axes').Subtitle.String)), "d_z");
h = H(contains([H.file], "change"));
ticks = string(findobj(h(1).figure, 'Type', 'axes').XTickLabel(:))';
verifyTrue(tc, startsWith(ticks(1), "patient (n = ") && startsWith(ticks(2), "control (n = "));
verifySubstring(tc, string(findobj(h(1).figure, 'Type', 'axes').YLabel.String), "(T1 - T0)");
end

function test_without_covariates_welch(tc)
[S, F] = simulated_study(tc, 20, 8);
S.covariates = {};
S.correlations(1).covariates = {};  S.correlations(2).covariates = {};
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'nocov', fullfile(tc.TestData.tmp, 'out2'));
verifyTrue(tc, all(G.StatisticalTest == "Welch t, permutations"));
verifyLessThan(tc, G.p_maxT(G.state == 1), 0.05);
verifyLessThan(tc, G.p_unc(G.state == 1), G.p_maxT(G.state == 1) + 1e-12);   % max correction is not below the raw p
verifyEqual(tc, unique(C.Covariates), "none");
end

function test_covariate_of_one_feature(tc)
% a feature whose group difference its own covariate explains (as the SD of
% a stationary surrogate explains part of the real SD, surrogate_variability):
% with it the difference goes; the other features keep S.covariates only
[S, F] = simulated_study(tc, 20, 11);
ids = unique(F.id, 'stable');
m = numel(ids);
z = randn(m, 1) + 1.5 * startsWith(ids, "CASE");         % the covariate differs between the groups
y = z + 0.3 * randn(m, 1);                               % and the feature follows it
Fz = table(ids, repmat("Variability", m, 1), zeros(m, 1), y, z, repmat("Variability_surrogate", m, 1), ...
    'VariableNames', {'id', 'feature', 'state', 'value', 'covariate', 'covariate_name'});
F.covariate = nan(height(F), 1);
F.covariate_name = repmat("", height(F), 1);
Fp = Fz;                                                 % the same values without the covariate
Fp.feature(:) = "Variability_plain";  Fp.covariate(:) = NaN;  Fp.covariate_name(:) = "";
[G, C] = permu_ttest_permu_corr_BNS(S, [F; Fz; Fp], 'fcov', fullfile(tc.TestData.tmp, 'out_fcov'));
v = G(G.Parameter == "Variability", :);
p = G(G.Parameter == "Variability_plain", :);
verifyTrue(tc, contains(v.StatisticalTest, "(age, Variability_surrogate)"));
verifyTrue(tc, contains(p.StatisticalTest, "(age)"));
verifyLessThan(tc, p.p_unc, 0.001);                      % found without the covariate
verifyGreaterThan(tc, p.diff, 1);                        % patients - controls
verifyLessThan(tc, abs(v.diff), p.diff / 2);             % mostly explained by it
verifyEqual(tc, v.g_unadjusted, p.g_unadjusted, 'AbsTol', 1e-12);   % Hedges' g of the raw values
verifyEqual(tc, v.g / p.g, v.diff / p.diff, 'RelTol', 1e-10);   % adjusted g: the adjusted difference over the same raw SD
verifyFalse(tc, any(contains(G.StatisticalTest(G.Parameter == "Coverage"), "surrogate")));
verifyTrue(tc, all(endsWith(C.Covariates(C.Parameter == "Variability"), ", Variability_surrogate")));
verifyFalse(tc, any(contains(C.Covariates(C.Parameter == "Coverage"), "surrogate")));
Fb = Fz([1 1], :);                                       % two states, two values of the covariate
Fb.state = [1; 2];  Fb.covariate = [0; 1];
verifyError(tc, @() permu_ttest_permu_corr_BNS(S, [F; Fz; Fb], 'fcov', fullfile(tc.TestData.tmp, 'out_fcov')), ...
    'permu:covariate');
end

function test_text_covariate_and_subgroup_comparison(tc)
[S, F] = simulated_study(tc, 20, 9);
S.covariates = {'age', 'sex'};
S.comparisons(2) = struct('name', 'patient older - control', 'A', {{'group', '==', 'patient'; 'age', '>', 25}}, ...
    'B', {{'group', '==', 'control'}});
G = permu_ttest_permu_corr_BNS(S, F, 'cov', fullfile(tc.TestData.tmp, 'out3'));
verifyTrue(tc, all(contains(G.StatisticalTest, "sex=women")));
verifyEqual(tc, unique(G.Comparison)', ["patient - control", "patient older - control"]);
verifyLessThan(tc, max(G.N_A(G.Comparison == "patient older - control")), 20);
end

function test_covariate_set_and_missing_columns(tc)
[S, F] = simulated_study(tc, 20, 10);
S.covariate_sets = struct('name', {'adjusted for MCCB', 'absent column'}, ...
    'correlations', {'Psychopathology', 'Psychopathology'}, ...
    'covariates', {{'age', 'MCCB_OVERALL_TSCR'}, {'age', 'CPZ_equival'}}, 'columns', {'^PSYRATS', '^PSYRATS'});
[~, C] = verifyWarning(tc, @() permu_ttest_permu_corr_BNS(S, F, 'covset', fullfile(tc.TestData.tmp, 'out4')), 'permu:covset');
verifyTrue(tc, any(C.CorrelationSet == "adjusted for MCCB"));
verifyFalse(tc, any(C.CorrelationSet == "absent column"));
verifyEqual(tc, unique(C.Covariates(C.CorrelationSet == "adjusted for MCCB")), "age, MCCB_OVERALL_TSCR");
end

function test_correlation_type_spearman(tc)
% S.correlation_type 'spearman': the partial Spearman r of partialcorr,
% named in StatisticalTest; Pearson and the wild bootstrap by default
[S, F, T] = simulated_study(tc, 20, 12);
[~, C] = permu_ttest_permu_corr_BNS(S, F, 'pearson', fullfile(tc.TestData.tmp, 'out_pearson'));
verifyTrue(tc, all(startsWith(C.StatisticalTest, "partial Pearson r, slope / HC3 SE, wild bootstrap (Rademacher, null imposed)")));
S.correlation_test = 'permutation';
S.correlation_type = 'spearman';
[~, C] = permu_ttest_permu_corr_BNS(S, F, 'spearman', fullfile(tc.TestData.tmp, 'out_spearman'));
verifyTrue(tc, all(startsWith(C.StatisticalTest, "partial Spearman r, slope / HC3 SE, Smith permutations")));
S.correlation_test = 'wild_bootstrap';
[~, Cw] = permu_ttest_permu_corr_BNS(S, F, 'wild', fullfile(tc.TestData.tmp, 'out_wild'));
verifyTrue(tc, all(endsWith(Cw.StatisticalTest, "wild bootstrap (Rademacher, null imposed)")));
verifyEqual(tc, Cw.r, C.r, 'AbsTol', 1e-12);                   % the same r and t, another null
verifyEqual(tc, Cw.t_hc3, C.t_hc3, 'AbsTol', 1e-12);
c = C(C.Scale == "PSYRATS_AudHall_Scale" & C.state == 2, :);
y = F.value(F.feature == "Coverage" & F.state == 2);
[~, row] = ismember(string(F.id(F.feature == "Coverage" & F.state == 2)), T.ID);
x = T.PSYRATS_AudHall_Scale(row);  age = T.age(row);
ok = ~isnan(x);
verifyEqual(tc, c.r, partialcorr(y(ok), x(ok), age(ok), 'Type', 'Spearman'), 'AbsTol', 1e-12);
end

function test_subject_table_formats_and_selection(tc)
S = tc.TestData.S;
T = table(["sub-01"; "sub-02"; "sub-03"; "sub-04"], ["control"; "patient"; "patient"; "control"], ...
    [23; NaN; 31; 40], 'VariableNames', {'participant_id', 'diagnosis', 'age'});
f = fullfile(tc.TestData.tmp, 'participants.tsv');
writetable(T, f, 'FileType', 'text', 'Delimiter', '\t');
txt = strrep(fileread(f), 'NaN', 'n/a');                     % BIDS writes n/a
fid = fopen(f, 'w'); fwrite(fid, txt); fclose(fid);
S.subs_info = f;  S.id_column = 'participant_id';  S.group_column = 'diagnosis';
S.groups = {'control', 'patient'};  S.id_regexp = '^(sub-\d+)';
R = read_subject_table(S);
verifyTrue(tc, isnan(R.age(2)));
[ids, g] = get_subject_groups(S, {'sub-01_task-rest_eeg', 'sub-02_task-rest_eeg', 'sub-03_task-rest_eeg'});
verifyEqual(tc, ids, ["sub-01"; "sub-02"; "sub-03"]);
verifyEqual(tc, g, [1; 2; 2]);
verifyEqual(tc, select_subjects(R, {'diagnosis', '==', 'Patient'; 'age', '>', 30}), [false; false; true; false]);
verifyEqual(tc, select_subjects(R, {'age', 'missing', []}), [false; true; false; false]);
end

function test_null_with_missing_values_is_calibrated(tc)
% 300 null datasets with missing values: about 5% of p < 0.05, for the
% correlation without covariates and the Welch test (PERMUTOOLS gives 50%
% and 0% here, because it keeps the counts and means of the unpermuted data)
rng(21);
n = 20;  nsim = 300;  pc = zeros(nsim, 1);  pg = pc;
for i = 1:nsim
    y = 25 + 5 * randn(n, 1);  x = 50 + 10 * randn(n, 1);  x(3) = NaN;
    R = perm_partial_corr_maxT(y, x, [], struct('n_perm', 199, 'seed', i, 'type', 'Pearson'));
    pc(i) = R.p_unc;
    Y = 25 + 5 * randn(2 * n, 2);  Y([2 5 30], 1) = NaN;
    G = perm_ancova_maxT(Y, [false(n, 1); true(n, 1)], [], struct('n_perm', 199, 'seed', i, 'n_boot', 0));
    pg(i) = G.p_unc(1);
end
verifyLessThan(tc, abs(mean(pc < 0.05) - 0.05), 0.035);
verifyLessThan(tc, abs(mean(pg < 0.05) - 0.05), 0.035);
end

function test_constant_and_undefined_features_are_not_tested(tc)
% a feature equal for everyone (e.g. a self-transition, always 0) is not
% tested; a state with fewer than 2 values per group gives NaN, not a p-value
[S, F] = simulated_study(tc, 10, 11);
ids = unique(F.id, 'stable');
F = [F; table(ids, repmat("OrgTM_1to1", numel(ids), 1), zeros(numel(ids), 1), zeros(numel(ids), 1), ...
    'VariableNames', F.Properties.VariableNames)];
sparse_vals = nan(numel(ids), 1);  sparse_vals(1) = 3;            % one subject only
F = [F; table(ids, repmat("Rare", numel(ids), 1), zeros(numel(ids), 1), sparse_vals, ...
    'VariableNames', F.Properties.VariableNames)];
F = F(~isnan(F.value) | F.feature ~= "Rare", :);
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'undefined', fullfile(tc.TestData.tmp, 'out5'));
verifyFalse(tc, any(G.Parameter == "OrgTM_1to1"));
verifyFalse(tc, any(C.Parameter == "OrgTM_1to1"));
verifyTrue(tc, all(isnan(G.p_unc(G.Parameter == "Rare"))));
end

function test_order_of_the_recordings_whatever_is_missing(tc)
% the recordings keep the caller's order in the tests (opts.ids): in F,
% when it lists the states one after the other (as the PSD does), a
% recording without a value for the first state came last, and every test
% drew other permutations (valid, but other p values); with opts.ids the
% other states' tests are those of the complete data
[S, F] = simulated_study(tc, 10, 11);
S.n_perm = 500;
ids = unique(F.id, 'stable');
[~, pos] = ismember(F.id, ids);
F = sortrows(addvars(F, pos), {'state', 'pos'});
F.pos = [];
Fm = F(2:end, :);                                   % the first recording has no value for state 1
verifyEqual(tc, F.id(1), ids(1));
verifyEqual(tc, F.state(1), 1);
out = fullfile(tc.TestData.tmp, 'order');
[G0, C0] = permu_ttest_permu_corr_BNS(S, F, 'order', fullfile(out, 'complete'));
[G1, C1] = permu_ttest_permu_corr_BNS(S, Fm, 'order', fullfile(out, 'missing'), struct('ids', ids));
G2 = permu_ttest_permu_corr_BNS(S, Fm, 'order', fullfile(out, 'missing_order_of_F'));
k = G0.state > 1;
verifyEqual(tc, G1.t(k), G0.t(k), 'AbsTol', 1e-12);
verifyEqual(tc, G1.p_unc(k), G0.p_unc(k), 'AbsTol', 1e-12);
verifyEqual(tc, G2.t(k), G0.t(k), 'AbsTol', 1e-12);
verifyNotEqual(tc, G2.p_unc(k), G0.p_unc(k));        % F's order: other permutations
verifyEqual(tc, G1.N_A(~k) + G1.N_B(~k), G0.N_A(~k) + G0.N_B(~k) - 1);
kc = C0.state > 1;
verifyEqual(tc, C1.p_unc(kc), C0.p_unc(kc), 'AbsTol', 1e-12);
end

function test_decimal_commas(tc)
% a semicolon table from Excel with European settings: "286,5" next to "400"
% (plain readtable gives NaN for it) and a column of decimals only
S = tc.TestData.S;
f = fullfile(tc.TestData.tmp, 'comma.csv');
fid = fopen(f, 'w');
fprintf(fid, 'ID;group;age;CPZ_equival\nCASE_001;patient;23,5;286,5\nCASE_002;patient;21;400\nCTRL_001;control;30,25;\n');
fclose(fid);
S.subs_info = f;
T = read_subject_table(S);
verifyEqual(tc, T.age, [23.5; 21; 30.25]);
verifyEqual(tc, T.CPZ_equival, [286.5; 400; NaN]);
end

function test_network_profiles(tc)
% a state whose connectivity is high inside the Yeo-7 visual network: VIS
% stands out against random and compact region sets; the other state, flat,
% shows nothing; without MNI centroids only the random-set comparison is made
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'rsn');
S.run_name = 'rsn_test';            % the folder must not depend on the network table changed below
S.figures = false;
T = readtable(S.network_table, 'TextType', 'string');
n = height(T);
vis = T.rsn_yeo7 == "VIS";
rng(12);
M = 0.3 + 0.02 * rand(n, n, 2);
M(vis, vis, 1) = 0.6;
for k = 1:2, M(:, :, k) = (M(:, :, k) + M(:, :, k)') / 2; end
results = struct('mean_wpli_maps', M, 'roi_labels', {cellstr(T.label)});
out = fullfile(bns_run_dir(S), 'Results');
mkdir(out);
save(fullfile(out, 'CAT_IC_dyn_test.mat'), 'results');
P = node_strength_RSN(S, 'test');
r = P(P.assignment == "rsn_yeo7" & P.network == "VIS", :);
verifyLessThan(tc, r.q_within(r.state == 1), 0.01);
verifyLessThan(tc, r.q_compact(r.state == 1), 0.01);
verifyGreaterThan(tc, r.p_within(r.state == 2), 0.01);
verifyFalse(tc, any(isnan(P.p_compact)));
writetable(T(:, {'label', 'rsn_yeo7'}), fullfile(tc.TestData.tmp, 'no_xyz.csv'));
S.network_table = fullfile(tc.TestData.tmp, 'no_xyz.csv');
P2 = verifyWarning(tc, @() node_strength_RSN(S, 'test'), 'node_strength_RSN:xyz');
verifyTrue(tc, all(isnan(P2.p_compact)) && all(isnan(P2.q_compact)));
verifyLessThan(tc, P2.q_within(P2.network == "VIS" & P2.state == 1), 0.01);
end

function test_network_profiles_other_and_one_region_networks(tc)
% "other" in any case and a blank cell are no network, as in the figures
% (network_labels); an assignment without a network of 2 or more regions
% is left out, not an error; a bar figure per assignment with S.figures,
% none without
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'rsn_other');
S.run_name = 'rsn_other_test';
S.figures = false;
T = readtable(S.network_table, 'TextType', 'string');
T = T(:, {'label', 'x_mni', 'y_mni', 'z_mni', 'rsn_yeo7'});
n = height(T);
vis = find(T.rsn_yeo7 == "VIS");
T.rsn_yeo7(vis(1)) = "other";  T.rsn_yeo7(vis(2)) = "OTHER";  T.rsn_yeo7(vis(3)) = "";
T.rsn_single = "N" + (1:n)';                             % every network one region
S.network_table = fullfile(tc.TestData.tmp, 'other_labels.csv');
writetable(T, S.network_table);
rng(13);
M = 0.3 + 0.02 * rand(n, n, 2);
for k = 1:2, M(:, :, k) = (M(:, :, k) + M(:, :, k)') / 2; end
results = struct('mean_wpli_maps', M, 'roi_labels', {cellstr(T.label)});
out = fullfile(bns_run_dir(S), 'Results');
mkdir(out);
save(fullfile(out, 'CAT_IC_dyn_test.mat'), 'results');
P = node_strength_RSN(S, 'test');
verifyEqual(tc, unique(string(P.assignment)), "rsn_yeo7");
verifyFalse(tc, any(ismember(lower(strtrim(string(P.network))), ["other", ""])));
verifyEqual(tc, P.n_nodes(P.network == "VIS" & P.state == 1), numel(vis) - 3);
fig = fullfile(analysis_dir(S), 'Network visualization', 'test');
verifyEmpty(tc, dir(fullfile(fig, 'BNS_RSN_*.png')));
S.figures = true;
node_strength_RSN(S, 'test');
verifyTrue(tc, isfile(fullfile(fig, 'BNS_RSN_rsn_yeo7_test.png')));
verifyFalse(tc, isfile(fullfile(fig, 'BNS_RSN_rsn_single_test.png')));
end

function test_subject_state_contrasts(tc)
% each state's mean minus the recording's mean; too few windows: NaN
X = [1 2; 3 4; 5 6; 7 8];
[C, n] = subject_state_contrasts(X, [1 1 2 2], 3, 1);
verifyEqual(tc, double(C), [-2 2 NaN; -2 2 NaN]);
verifyEqual(tc, n, [2 2 0]);
C = subject_state_contrasts(X, [1 1 2 2], 3, 3);
verifyTrue(tc, all(isnan(C(:))));
end

function test_spin_permutations(tc)
% the spin test reorders the regions within each hemisphere, and the
% regions that receive a network's label stay close together, unlike
% random labels
S = tc.TestData.S;
T = readtable(S.network_table, 'TextType', 'string');
n = height(T);
G = atlas_regions(S, cellstr(T.label), T);
verifyEqual(tc, size(G.sphere), [n 3]);
verifyLessThan(tc, G.fit_mm, 5);                        % cortex mapped onto the table's MNI centroids
perm = spin_permutations(G, 200, RandStream('mrg32k3a', 'Seed', 3));
xyz = [T.x_mni, T.y_mni, T.z_mni];
vis = T.rsn_yeo7 == "VIS";
D = sqrt(sum((permute(xyz, [1 3 2]) - permute(xyz, [3 1 2])) .^ 2, 3));
spread = @(m) sum(D(m, m), 'all') / (nnz(m) * (nnz(m) - 1));   % mean distance between the regions
d_spin = zeros(200, 1);  d_rand = d_spin;
for r = 1:200
    verifyEqual(tc, sort(perm(r, :)), 1:n);
    verifyEqual(tc, G.hemi(perm(r, :)), G.hemi);
    d_spin(r) = spread(vis(perm(r, :)));
    d_rand(r) = spread(vis(randperm(n)));
end
verifyLessThan(tc, mean(d_spin), mean(d_rand) - 10);   % mm
end

function test_network_block_tests_find_planted_block(tc)
% contrasts raised inside the visual network in state 1 for every
% recording: VIS-VIS is found against both nulls and is the label of
% state 1 in the resamples; state 2, noise only, shows nothing. The spin
% p of the visual network cannot go far below 0.01: rotations about an
% axis through the occipital pole leave this compact network in place
S = tc.TestData.S;
T = readtable(S.network_table, 'TextType', 'string');
n = height(T);
idx = find(tril(true(n), -1));
G = atlas_regions(S, cellstr(T.label), T);
rng(5);
C = 0.02 * randn(numel(idx), 2, 40);
vis = T.rsn_yeo7 == "VIS";
in = vis & vis';
in = in(idx);
C(in, 1, :) = C(in, 1, :) + 0.01;
C(:, 2, 1:3) = NaN;                                      % state 2 absent from 3 recordings
[P, maps] = network_block_tests(single(C), T, G, struct('n_perm', 2000, 'n_boot', 100, 'seed', 1));
r = P(P.assignment == "rsn_yeo7" & P.network_a == "VIS" & P.network_b == "VIS", :);
verifyLessThan(tc, r.p_spin(r.state == 1), 0.01);
verifyLessThan(tc, r.q_random(r.state == 1), 0.05);
verifyGreaterThan(tc, r.z_spin(r.state == 1), 3);
verifyGreaterThan(tc, r.boot_top(r.state == 1), 0.9);
verifyEqual(tc, r.n_edges(1), nnz(vis) * (nnz(vis) - 1) / 2);
verifyEqual(tc, maps.n, [40 37]);
verifyEqual(tc, size(maps.t), [n n 2]);
s2 = P(P.assignment == "rsn_yeo7" & P.state == 2, :);
verifyGreaterThan(tc, min(s2.q_spin), 0.05);
verifyEqual(tc, height(s2), 28);                         % 7 networks and 21 pairs
end

function test_network_block_tests_leave_out_other(tc)
% a blank or missing cell and "other" in any case are no network, as in
% the connectograms (network_labels): no block of theirs
S = tc.TestData.S;
T = readtable(S.network_table, 'TextType', 'string');
T = T(:, {'label', 'rsn_yeo7'});
n = height(T);
T.rsn_yeo7(1) = "other";  T.rsn_yeo7(2) = "";  T.rsn_yeo7(3) = missing;  T.rsn_yeo7(4) = " OTHER";
rng(6);
C = single(0.02 * randn(n * (n - 1) / 2, 1, 5));
P = network_block_tests(C, T, struct('sphere', []), struct('n_perm', 20, 'n_boot', 5, 'seed', 1));
nets = setdiff(unique(network_labels(T.rsn_yeo7)), "Other");
verifyEqual(tc, unique([P.network_a; P.network_b]), nets);
verifyEqual(tc, height(P), numel(nets) * (numel(nets) + 1) / 2);
end

function test_state_network_contrast_figure_grey_where_not_tested(tc)
% a state in no recording (state 2) has no z: its panel of the block
% figure is the axes' grey ("not tested"), not the colour of a z (the
% contrasts read from the cache of a stage 3 run)
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'blocks');
S.run_name = 'blocks_test';
S.figures = true;
S.network_tests.n_perm = 50;  S.network_tests.n_boot = 5;
T = readtable(S.network_table, 'TextType', 'string');
T = T(:, {'label', 'x_mni', 'y_mni', 'z_mni', 'rsn_yeo7'});
S.network_table = fullfile(tc.TestData.tmp, 'blocks_networks.csv');
writetable(T, S.network_table);
n = height(T);
results = struct('mean_wpli_maps', zeros(n, n, 2), 'roi_labels', {cellstr(T.label)});
run_id = 'r1';
out = fullfile(bns_run_dir(S), 'Results');
mkdir(out);
save(fullfile(out, 'CAT_IC_dyn_b.mat'), 'results', 'run_id');
rng(7);
C = single(0.02 * randn(n * (n - 1) / 2, 2, 12));
C(:, 2, :) = NaN;
n_win = [20 * ones(1, 12); zeros(1, 12)];
min_windows = S.network_tests.min_windows;
vis = fullfile(analysis_dir(S), 'Network visualization', 'b');
mkdir(vis);
save(fullfile(vis, 'state_contrasts_b.mat'), 'C', 'n_win', 'run_id', 'min_windows');
P = state_network_contrast(S, 'x', 'y', 'b');
verifyTrue(tc, all(isnan(P.z_random(P.state == 2))) && ~any(isnan(P.z_random(P.state == 1))));
I = imread(fullfile(vis, 'BNS_network_blocks_rsn_yeo7_b.png'));
grey = all(I == 204, 3);                                 % the axes' grey (0.8)
verifyGreaterThan(tc, nnz(grey), 0.1 * numel(grey));
end

function test_state_figures_and_deviation_files(tc)
% the state figures are written; the BrainNet deviation files keep the 5%
% largest differences with their signs; the deviations average to zero
% over the windows
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'figs');
S.run_name = 'figs_test';
T = readtable(S.network_table, 'TextType', 'string');
n = height(T);
rng(4);
M = 0.4 + 0.05 * rand(n, n, 3);
for k = 1:3, M(:, :, k) = (M(:, :, k) + M(:, :, k)') / 2; end
results = struct('mean_wpli_maps', M, 'kept_maps', M, 'labels', [ones(1, 50), 2 * ones(1, 30), 3 * ones(1, 20)], ...
    'roi_labels', {cellstr(T.label)});
out = fullfile(bns_run_dir(S), 'Results');
mkdir(out);
save(fullfile(out, 'CAT_IC_dyn_f.mat'), 'results');
[D, ~, coverage] = state_deviation_maps(results);
verifyEqual(tc, coverage, [0.5 0.3 0.2], 'AbsTol', 1e-12);
verifyEqual(tc, sum(D .* reshape(coverage, 1, 1, 3), 3), zeros(n), 'AbsTol', 1e-12);
plot_state_networks(S, 'f');
vis = fullfile(bns_run_dir(S), 'Analysis', 'Network visualization', 'f');
for f = {'BNS_circular_f.png', 'BNS_brain_f.png', 'BNS_brain_mean_f.png'}
    verifyTrue(tc, isfile(fullfile(vis, f{1})), f{1});
end
compute_export_nodes_edges(S, 'f');
E = readmatrix(fullfile(vis, 'Top 5percent edges', 'CAT_IC_states_01_deviation_f.edge'), 'FileType', 'text');
verifyEqual(tc, nnz(triu(E, 1)), round(0.05 * n * (n - 1) / 2));
verifyTrue(tc, any(E(:) < 0) && any(E(:) > 0));
node = fullfile(vis, 'No thresholding', 'CAT_IC_states_01_strength_f.node');
N = readtable(node, 'FileType', 'text', 'Delimiter', ' ', 'ReadVariableNames', false, 'TextType', 'string');
verifyEqual(tc, N{:, 4}, T.rsn_yeo7_code);                % the Yeo-7 codes of the table
verifyEqual(tc, N{:, 6}, T.short_label);
% a table for another atlas, in the documented format (label, rsn_*, and
% the coordinates): no short_label or codes; then without coordinates
T2 = removevars(T, intersect(T.Properties.VariableNames, {'short_label', 'rsn_lab', 'rsn_lab_code', 'rsn_yeo7', ...
    'rsn_yeo7_code', 'rsn_yeo7_fraction', 'rsn_yeo7_coverage'}, 'stable'));
T2.rsn_other = T.rsn_yeo7;
S.network_table = fullfile(tc.TestData.tmp, 'other_atlas.csv');
writetable(T2, S.network_table);
compute_export_nodes_edges(S, 'f');
N = readtable(node, 'FileType', 'text', 'Delimiter', ' ', 'ReadVariableNames', false, 'TextType', 'string');
[~, code] = ismember(T.rsn_yeo7, unique(T.rsn_yeo7, 'stable'));
verifyEqual(tc, N{:, 4}, code);                            % the networks' order of appearance
verifyEqual(tc, N{:, 6}, regexprep(T.label, '\s+', '_'));
writetable(removevars(T2, {'x_mni', 'y_mni', 'z_mni'}), S.network_table);
compute_export_nodes_edges(S, 'f');
verifyFalse(tc, isfile(node));
verifyTrue(tc, isfile(fullfile(vis, 'No thresholding', 'CAT_IC_states_01_f.edge')));
end

function test_top_edges_leaves_out_nan(tc)
% edges that are not numbers are set to 0 by top_edges, not kept
A = [0 1 NaN; 1 0 -2; NaN -2 0];
verifyEqual(tc, top_edges(A, 1 / 3, 'absolute'), [0 0 0; 0 0 -2; 0 -2 0]);
verifyEqual(tc, top_edges(A, 1 / 3, 'positive'), [0 1 0; 1 0 0; 0 0 0]);
end

function test_state_free_summary(tc)
% state-free features: variability and autocorrelation of the window means
% (pairs across a cut left out), gradient scores along back-front,
% positions of the recordings on the axes, components (a global one turned
% positive, the next one following the planted front gradient)
S = tc.TestData.S;
nodes = readtable(S.network_table, 'TextType', 'string');
nr = height(nodes);
unit = @(v) (v - mean(v)) / norm(v - mean(v));
front = unit(nodes.y_mni);
rng(8);
nw = 600;
c = [1:300, 1001:1300]';                             % window centres (steps of 1): a cut after window 300
ok1 = [c(3:end) - c(1:end - 2) == 2; false(2, 1)];
ok3 = [c(11:end) - c(1:end - 10) == 10; false(10, 1)];
for s = 1:6
    a = filter(1, [1 -0.8], randn(nw, 1));            % AR(1): autocorrelation 0.8^lag
    g = randn(nw, 1);                                % a global fluctuation, larger
    st = 0.3 + 0.01 * s * front' + 0.02 * a * front' + 0.01 * g * ones(1, nr) + 0.001 * randn(nw, nr);
    R(s) = struct('conn', mean(st, 2), 'strength', st, 'clustering', 0.2 + 0.01 * randn(nw, 1), ...
        'path_length', 2 + 0.1 * randn(nw, 1), 'lag1', 2, 'lag3', 10, 'ok1', ok1, 'ok3', ok3); %#ok<AGROW>
end
[P, coef, lat, r_axes] = state_free_summary(R, nodes);
verifyEqual(tc, height(P), 6);
x = (R(2).strength - mean(R(2).strength, 1)) * front;
verifyEqual(tc, P.sd_front(2), std(x), 'AbsTol', 1e-12);
xc = x - mean(x);  i = find(ok1(1:end - 2));
verifyEqual(tc, P.ac_front(2), mean(xc(i) .* xc(i + 2)) / mean(xc .^ 2), 'AbsTol', 1e-12);
verifyEqual(tc, numel(i), nw - 4);                   % 2 pairs across the cut left out
verifyEqual(tc, median(P.ac_front), 0.8 ^ 2, 'AbsTol', 0.1);
verifyEqual(tc, P.pos_front, 0.01 * ((1:6)' - 3.5), 'AbsTol', 0.012);   % the AR mean moves it (SD 0.004)
verifyGreaterThan(tc, corr(P.pos_front, (1:6)'), 0.95);
verifyEqual(tc, P.cv_conn, 100 * P.sd_conn ./ P.mean_conn, 'AbsTol', 1e-12);
verifyTrue(tc, all(coef(:, 1) > 0));                 % the global component, positive
verifyGreaterThan(tc, r_axes(2, 1), 0.99);           % then the front gradient, front positive
verifyGreaterThan(tc, sum(lat(1:2)), 0.95);
verifyEqual(tc, P.ac_pc2, P.ac_front, 'AbsTol', 0.05);
end

function test_spectral_profile_of_recordings(tc)
% the spectral profile of two example recordings and of a file that cannot
% be read (missing values, a warning): computed once, then read from the
% cache, and joined to the subject table by ID (covariates)
S = tc.TestData.S;  S.core_duration = 30;
[src, names, files] = example_recordings(S);
S.data = fullfile(tc.TestData.tmp, 'spectral_data');
mkdir(S.data);
for i = [1 5]                                                    % a control and a patient
    copyfile(fullfile(src, files{i}), S.data);
end
writelines("not an EEG file", fullfile(S.data, 'sub-9999_task-Rest_eeg_ready.set'));
ids = string(names([1 5]))';
S.results = fullfile(tc.TestData.tmp, 'spectral_results');
S.parallel = false;
lastwarn('');
evalc('[P, tested] = spectral_profile_features(S);');
[~, id] = lastwarn();
verifyEqual(tc, id, 'spectral_profile:failed');
verifyEqual(tc, P.ID, [sort(ids); "sub-9999"]);
x = [P.exponent_all, P.offset_all, P.log_alpha_post, P.hf_temporal, P.eye_frontopolar];
verifyTrue(tc, all(isfinite(x(1:2, :)), 'all') && all(isnan(x(3, :))));
verifyEqual(tc, P.IAF_flag(3), "failed");
verifyTrue(tc, all(ismember(tested, P.Properties.VariableNames)));
verifyTrue(tc, isfile(fullfile(S.results, 'Connectivity', 'spectral_profile.csv')));
txt = evalc('P2 = spectral_profile_features(S);');
verifySubstring(tc, txt, '3 recordings, 0 to compute');
verifyTrue(tc, isequaln(P2, P));
S.subs_info = fullfile(tc.TestData.tmp, 'spectral_subjects.csv');
writetable(table([ids(2); ids(1); "sub-0001"], ["patient"; "control"; "control"], [1; 2; 3], ...
    'VariableNames', {'ID', 'group', 'alpha_pw_post'}), S.subs_info);
T = read_subject_table(S);
[~, k] = ismember(ids([2 1]), P.ID);
verifyEqual(tc, T.exponent_all, [P.exponent_all(k); NaN], 'AbsTol', 1e-12);   % joined by ID (via the CSV); missing for sub-0001
verifyEqual(tc, T.alpha_pw_post, [1; 2; 3]);                     % a column of the table is kept
S.spectral_profile = false;
verifyFalse(tc, ismember('exponent_all', read_subject_table(S).Properties.VariableNames));
end

function test_features_of_another_run_are_refused(tc)
% stage 4 reads only feature files of the current stage 3 run
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'stale');
S.run_name = 'stale_test';
out = fullfile(bns_run_dir(S), 'Results');
mkdir(out);
results = struct('labels', 1); run_id = 'current'; %#ok<NASGU>
save(fullfile(out, 'CAT_IC_dyn_t.mat'), 'results', 'run_id');
microfeatures_ctrl = struct('ids', {{'a'}}, 'Coverage', {{[50 50]}}, 'run_id', 'current'); %#ok<NASGU>
save(fullfile(out, 'microfeatures_ctrl_t.mat'), 'microfeatures_ctrl');
F = load_bns_features(S, 'microfeatures', 'microfeatures', 'raw', 't', {'Coverage'});
verifyEqual(tc, height(F), 2);
microfeatures_psych = struct('ids', {{'b'}}, 'Coverage', {{[40 60]}}, 'run_id', 'earlier'); %#ok<NASGU>
save(fullfile(out, 'microfeatures_psych_t.mat'), 'microfeatures_psych');
verifyError(tc, @() load_bns_features(S, 'microfeatures', 'microfeatures', 'raw', 't', {'Coverage'}), ...
    'load_bns_features:stale');
end

function test_fingerprints(tc)
% file fingerprints follow the content, not the date or the folder;
% the fallback text hash differs between texts
d = tc.TestData.tmp;
f1 = fullfile(d, 'fp1.txt');  f2 = fullfile(d, 'sub', 'fp1.txt');
mkdir(fileparts(f2));
writelines("abc", f1);  pause(1.1);  writelines("abc", f2);
verifyEqual(tc, file_fingerprint({f1}), file_fingerprint({f2}));
writelines("abd", f2);
verifyNotEqual(tc, file_fingerprint({f1}), file_fingerprint({f2}));
% a file above max_bytes (500 MB by default) is hashed by content too: an
% edit that keeps its size changes it
verifyNotEqual(tc, file_fingerprint({f1}, 1), file_fingerprint({f2}, 1));
h = {hash_text('a', true), hash_text('b', true), hash_text(repmat('x', 1, 5000), true)};
verifyEqual(tc, numel(unique(h)), 3);
verifyEqual(tc, cellfun(@numel, h), [16 16 16]);
verifyNotEqual(tc, hash_text('a'), hash_text('b'));
end

function test_welch_G_equals_welch_and_its_formula(tc)
% Without covariates the Welch-type G is Welch's t; with
% covariates it is c'b / sqrt(c' inv(X'WX) c) with each group's weight
% sum(R_ii) / sum(r_i^2) over the group (Winkler et al. 2014)
rng(31);
n0 = 15;  n1 = 32;  grp = [false(n0, 1); true(n1, 1)];
Y = randn(n0 + n1, 4);  Y(grp, :) = 2 * Y(grp, :) + 1;
[G, ~, df] = welch_G(Y, [ones(n0 + n1, 1), double(grp)], [0; 1], grp);
a = Y(~grp, :);  b = Y(grp, :);
verifyEqual(tc, G, (mean(b) - mean(a)) ./ sqrt(var(a) / n0 + var(b) / n1), 'AbsTol', 1e-10);
[~, ~, ~, st] = ttest2(b, a, 'Vartype', 'unequal');
verifyEqual(tc, df, st.df, 'RelTol', 1e-10);            % Welch-Satterthwaite (PALM's df: test_reference_statistics)
X = [ones(n0 + n1, 1), double(grp), randn(n0 + n1, 2)];  c = [0; 1; 0; 0];
G = welch_G(Y, X, c, grp);
Rd = diag(eye(n0 + n1) - X * pinv(X));
for j = 1:4
    bj = X \ Y(:, j);  r = Y(:, j) - X * bj;
    w = zeros(n0 + n1, 1);
    w(~grp) = sum(Rd(~grp)) / sum(r(~grp) .^ 2);
    w(grp) = sum(Rd(grp)) / sum(r(grp) .^ 2);
    verifyEqual(tc, G(j), c' * bj / sqrt(c' * ((X' * diag(w) * X) \ c)), 'RelTol', 1e-10);
end
end

function test_ancova_with_unequal_groups_is_calibrated(tc)
% 15 vs 32 subjects, twice the SD in the small group, an age
% covariate and no group effect: the pooled-variance ANCOVA rejected about
% 11% of the null datasets at 0.05; with the Welch-type G about 5%
rng(32);
nsim = 500;  p = zeros(nsim, 1);
isB = [true(15, 1); false(32, 1)];
for i = 1:nsim
    age = 30 + 8 * randn(47, 1);
    y = 0.05 * age + randn(47, 1) .* (1 + isB);
    R = perm_ancova_maxT(y, isB, age, struct('n_perm', 199, 'seed', i, 'n_boot', 0));
    p(i) = R.p_unc;
end
verifyLessThan(tc, mean(p < 0.05), 0.07);
verifyGreaterThan(tc, mean(p < 0.05), 0.03);
end

function test_family_adjustment(tc)
% tables without p_maxT_family (made otherwise): the Simes family p. By
% hand: family A (p 0.001 0.02 0.04) has Simes p 0.003, family
% B (0.3 0.6) 0.6; BH over the 2 families selects A only (R = 1, F = 2), so
% A's within-family q (0.003 0.03 0.04) are doubled
A = table([0.001; 0.02; 0.04], fdr_bh([0.001; 0.02; 0.04]), 'VariableNames', {'p_unc', 'q_fdr'});
B = table([0.3; 0.6], fdr_bh([0.3; 0.6]), 'VariableNames', {'p_unc', 'q_fdr'});
[T, fams] = family_adjust({A, B}, {repmat("A", 3, 1), repmat("B", 2, 1)}, 0.05);
verifyEqual(tc, fams.family_p, [0.003; 0.6], 'AbsTol', 1e-12);
verifyEqual(tc, fams.family_q, [0.006; 0.6], 'AbsTol', 1e-12);
verifyEqual(tc, [fams.F(1), fams.R(1)], [2, 1]);
verifyEqual(tc, T{1}.q_bb, [0.006; 0.06; 0.08], 'AbsTol', 1e-12);
verifyEqual(tc, T{1}.significant, [true; false; false]);
verifyTrue(tc, all(isnan(T{2}.q_bb)) && ~any(T{2}.significant));
% 1000 null runs of 30 families of 10 tests: FDR within each family alone
% finds something in most runs; with the adjustment over families in about
% 5% of them (Monte Carlo SD 0.7%)
rng(1, 'twister');
nr = 1000;  any_q = 0;  any_bb = 0;
for r = 1:nr
    tabs = cell(1, 30);  fam = cell(1, 30);
    for f = 1:30
        p = rand(10, 1);
        tabs{f} = table(p, fdr_bh(p), 'VariableNames', {'p_unc', 'q_fdr'});
        fam{f} = repmat(string(f), 10, 1);
    end
    T = family_adjust(tabs, fam, 0.05);
    any_q = any_q + any(cellfun(@(t) any(t.q_fdr <= 0.05), T));
    any_bb = any_bb + any(cellfun(@(t) any(t.significant), T));
end
verifyGreaterThan(tc, any_q / nr, 0.5);
verifyLessThan(tc, any_bb / nr, 0.07);
end

function test_family_adjustment_max_statistic(tc)
% by hand: family A (family_p 0.001; family-wise p of its tests
% 0.001 0.03 0.2), family B (0.4; 0.4 0.5); Benjamini-Hochberg over the 2
% families selects A only (family q 0.002; F = 2, R = 1): p_bb =
% p_maxT_family x F / R. A family of two tables with different family_p
% (not done by the pipeline): Bonferroni over its 2 parts
A = table([0.001; 0.01; 0.05], [0.001; 0.03; 0.2], repmat(0.001, 3, 1), ...
    'VariableNames', {'p_unc', 'p_maxT_family', 'family_p'});
A.q_fdr = fdr_bh(A.p_unc);
B = table([0.2; 0.3], [0.4; 0.5], [0.4; 0.4], 'VariableNames', {'p_unc', 'p_maxT_family', 'family_p'});
B.q_fdr = fdr_bh(B.p_unc);
[T, fams] = family_adjust({A, B}, {repmat("A", 3, 1), repmat("B", 2, 1)}, 0.05);
verifyEqual(tc, fams.family_p, [0.001; 0.4], 'AbsTol', 1e-12);
verifyEqual(tc, fams.family_test, ["max-statistic"; "max-statistic"]);
verifyEqual(tc, fams.family_q, [0.002; 0.4], 'AbsTol', 1e-12);
verifyEqual(tc, T{1}.p_bb, [0.002; 0.06; 0.4], 'AbsTol', 1e-12);
verifyEqual(tc, T{1}.significant, [true; false; false]);
verifyTrue(tc, all(isnan(T{2}.p_bb)) && ~any(T{2}.significant));
verifyFalse(tc, ismember('q_bb', T{1}.Properties.VariableNames));
[T, fams] = family_adjust({A, B}, {repmat("A", 3, 1), repmat("A", 2, 1)}, 0.05);
verifyEqual(tc, fams.family_p, 0.002, 'AbsTol', 1e-12);
verifyEqual(tc, T{1}.p_bb, [0.002; 0.06; 0.4], 'AbsTol', 1e-12);
verifyEqual(tc, T{2}.p_bb, [0.8; 1], 'AbsTol', 1e-12);
% with the number of permutations, the 95% Clopper-Pearson
% interval of family_p (p = (1 + c) / (n_perm + 1), c permutations at
% least as extreme); none for a family of two parts (Bonferroni) or Simes
A.family_p(:) = 10 / 10000;                          % c = 9 of 9999
[~, fams] = family_adjust({A, B}, {repmat("A", 3, 1), repmat("B", 2, 1)}, 0.05, 9999);
verifyEqual(tc, fams.family_p_mc_low(1), betainv(0.025, 9, 9991), 'AbsTol', 1e-12);
verifyEqual(tc, fams.family_p_mc_high(1), betainv(0.975, 10, 9990), 'AbsTol', 1e-12);
verifyLessThan(tc, fams.family_p_mc_low(1), 9 / 9999);
verifyGreaterThan(tc, fams.family_p_mc_high(1), 9 / 9999);
A.family_p(:) = 1 / 10000;                           % c = 0: the lower bound 0
[~, fams] = family_adjust({A, B}, {repmat("A", 3, 1), repmat("B", 2, 1)}, 0.05, 9999);
verifyEqual(tc, fams.family_p_mc_low(1), 0);
verifyEqual(tc, fams.family_p_mc_high(1), 1 - 0.025 ^ (1 / 9999), 'AbsTol', 1e-12);
[~, fams] = family_adjust({A, B}, {repmat("A", 3, 1), repmat("A", 2, 1)}, 0.05, 9999);
verifyTrue(tc, isnan(fams.family_p_mc_low) && isnan(fams.family_p_mc_high));   % two parts
P = table([0.001; 0.02], fdr_bh([0.001; 0.02]), 'VariableNames', {'p_unc', 'q_fdr'});
[~, fams] = family_adjust({P}, {repmat("S", 2, 1)}, 0.05, 9999);
verifyTrue(tc, isnan(fams.family_p_mc_low));                                     % Simes
[~, fams] = family_adjust({A, B}, {repmat("A", 3, 1), repmat("B", 2, 1)}, 0.05);
verifyFalse(tc, ismember('family_p_mc_low', fams.Properties.VariableNames));     % without n_perm: no interval
end

function test_family_wise_p_over_the_family(tc)
% a family (feature family x comparison, or x correlation set)
% is tested by its largest |z| against the largest of each permutation,
% on the permutations its tests share. One feature with complete data: the
% family of a comparison is that feature's states, so p_maxT_family is
% its p_maxT and family_p the smallest; a correlation set spans two
% scores, so its p_maxT_family is never below the per-score p_maxT
[S, F] = simulated_study(tc, 20, 7);
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'fw', fullfile(tc.TestData.tmp, 'out_fw'));
verifyEqual(tc, G.p_maxT_family, G.p_maxT, 'AbsTol', 1e-12);
for c = unique(G.Comparison)'
    g = G(G.Comparison == c, :);
    verifyEqual(tc, g.family_p, repmat(min(g.p_maxT), height(g), 1), 'AbsTol', 1e-12);
end
verifyEqual(tc, numel(unique(C.Scale)), 2);
for s = unique(C.CorrelationSet)'
    c = C(C.CorrelationSet == s, :);
    verifyEqual(tc, c.family_p, repmat(min(c.p_maxT_family), height(c), 1), 'AbsTol', 1e-12);
    verifyGreaterThanOrEqual(tc, c.p_maxT_family, c.p_maxT - 1e-12);
end
% a second feature, with values missing in one state: one family p over
% both features, and the first feature's family-wise p never smaller than
% in its own family (the same permutations, a larger maximum)
F2 = F;  F2.feature(:) = "Duration";  F2.value = F2.value + randn(height(F2), 1);
F2(F2.state == 3 & startsWith(F2.id, "CTRL_00"), :) = [];
G2 = permu_ttest_permu_corr_BNS(S, [F; F2], 'fw2', fullfile(tc.TestData.tmp, 'out_fw2'));
for c = unique(G2.Comparison)'
    verifyEqual(tc, numel(unique(G2.family_p(G2.Comparison == c))), 1);
end
verifyGreaterThanOrEqual(tc, G2.p_maxT_family, G2.p_maxT - 1e-12);
verifyGreaterThanOrEqual(tc, G2.p_maxT_family(G2.Parameter == "Coverage"), G.p_maxT_family - 1e-12);
verifyLessThan(tc, G2.p_maxT_family(G2.Parameter == "Coverage" & G2.state == 1), 0.01);   % the planted effect
end

function test_covariate_missing_in_a_group_is_left_out(tc)
% A covariate that one group does not have (here a symptom score,
% NaN for every control) is left out of the group comparison with a
% warning, instead of leaving every test with N = 0
[S, F] = simulated_study(tc, 20, 13);
S.covariates = {'age', 'PSYRATS_AudHall_Scale'};
G = verifyWarning(tc, @() permu_ttest_permu_corr_BNS(S, F, 'covgroup', fullfile(tc.TestData.tmp, 'out6')), 'permu:covariates');
verifyTrue(tc, all(contains(G.StatisticalTest, "age")) && ~any(contains(G.StatisticalTest, "PSYRATS")));
verifyEqual(tc, unique([G.N_A; G.N_B]), 20);
verifyTrue(tc, all(isfinite(G.p_unc)));
end

function test_a_perfect_fit_gives_no_p_value(tc)
% an outcome among its own covariates: the residuals are rounding, so G
% and its p are NaN (not a number such as G 1.92, p 0.044 from rounding)
rng(3);
n = 30;  b = [false(15, 1); true(15, 1)];
age = 30 + 5 * randn(n, 1);  y = randn(n, 1) + b;
o = struct('n_perm', 199, 'seed', 1, 'n_boot', 0);
[R, D] = perm_ancova_maxT([y, y + randn(n, 1)], b, [age, y], o);
verifyTrue(tc, isnan(R.t(1)) && isnan(R.p_unc(1)) && isnan(R.p_maxT(1)) && isnan(D.df(1)));
verifyTrue(tc, isfinite(R.p_unc(2)) && isfinite(R.p_maxT(2)));     % not a perfect fit: tested
R0 = perm_ancova_maxT(y, b, age, o);
verifyTrue(tc, isfinite(R0.p_unc));
end

function test_a_measure_is_not_its_own_covariate(tc)
% S.covariates = {'age', 'IAF'}: the IAF is tested adjusted for age only
% (not for itself: a perfect fit), the other features for both; IAF_cov
% counts as the IAF; also in the correlations
[S, F, T] = simulated_study(tc, 20, 14);
ids = unique(F.id, 'stable');
m = numel(ids);
iaf = 10 + 0.5 * randn(m, 1) - 0.6 * startsWith(ids, "CASE");
[~, row] = ismember(ids, T.ID);
T.IAF = nan(height(T), 1);
T.IAF(row) = iaf;
T.IAF_cov = T.IAF;  T.IAF_cov(1) = 9.5;                   % the CoG where there is no peak
writetable(T, S.subs_info);
S.iaf.measure = 'paf';
S.covariates = {'age', 'IAF'};
Fi = table(ids, repmat("IAF", m, 1), zeros(m, 1), iaf, 'VariableNames', F.Properties.VariableNames);
out = fullfile(tc.TestData.tmp, 'out_own');
txt = evalc('[G, C] = permu_ttest_permu_corr_BNS(S, [F; Fi], ''own'', out);');
g = G(G.Parameter == "IAF", :);
verifyEqual(tc, g.StatisticalTest, "ANCOVA (age), Welch-type G, Freedman-Lane permutations");
verifyLessThan(tc, g.p_unc, 0.05);                         % the planted difference
verifyTrue(tc, all(contains(G.StatisticalTest(G.Parameter == "Coverage"), "(age, IAF)")));
verifySubstring(tc, txt, 'a covariate is not used for its own measure: IAF (IAF)');
S.covariates = {'age', 'IAF_cov'};
S.correlations(2).covariates = {'age', 'IAF_cov'};
evalc('[G, C] = permu_ttest_permu_corr_BNS(S, [F; Fi], ''own'', out);');
verifyEqual(tc, G.StatisticalTest(G.Parameter == "IAF"), "ANCOVA (age), Welch-type G, Freedman-Lane permutations");
in = C.CorrelationSet == "Psychopathology";
verifyEqual(tc, unique(C.Covariates(in & C.Parameter == "IAF")), "age");
verifyEqual(tc, unique(C.Covariates(in & C.Parameter == "Coverage")), "age, IAF_cov");
end

function test_a_quantity_is_not_adjusted_for_itself_measured_otherwise(tc)
% stage 4's power features of a band covering alpha (the family's band,
% opts.band) are not adjusted for the spectral profile's alpha power, the
% windows' muscle index not for the temporal high-frequency index, one
% alpha power measure not for another; other features, and the power of a
% band without alpha, keep every covariate
[S, F, T] = simulated_study(tc, 20, 16);
ids = unique(F.id, 'stable');
m = numel(ids);
rs = RandStream('mt19937ar', 'Seed', 1016);              % not 16: simulated_study's draws (age)
[~, row] = ismember(ids, T.ID);
T.alpha_pw_post = nan(height(T), 1);  T.alpha_pw_post(row) = randn(rs, m, 1);
T.hf_temporal = nan(height(T), 1);  T.hf_temporal(row) = randn(rs, m, 1);
writetable(T, S.subs_info);
S.covariates = {'age', 'alpha_pw_post', 'hf_temporal'};
S.correlations = S.correlations([]);
S.bands = struct('name', {'alpha', 'beta'}, 'fmin', {8, 13}, 'fmax', {13, 30});
one = @(name) table(ids, repmat(string(name), m, 1), zeros(m, 1), randn(rs, m, 1), ...
    'VariableNames', F.Properties.VariableNames);
Fp = [one('logpower_all'); one('mean_power'); one('mean_muscle'); one('log_alpha_post'); one('sd_power')];
out = fullfile(tc.TestData.tmp, 'out_same');
txt = evalc('G = permu_ttest_permu_corr_BNS(S, Fp, ''same'', out, struct(''band'', ''alpha''));');
cov = @(G, p) extractBetween(G.StatisticalTest(find(G.Parameter == p, 1)), "ANCOVA (", ")");
verifyEqual(tc, cov(G, "logpower_all"), "age, hf_temporal");
verifyEqual(tc, cov(G, "mean_power"), "age, hf_temporal");
verifyEqual(tc, cov(G, "mean_muscle"), "age, alpha_pw_post");
verifyEqual(tc, cov(G, "log_alpha_post"), "age, hf_temporal");
verifyEqual(tc, cov(G, "sd_power"), "age, alpha_pw_post, hf_temporal");
verifySubstring(tc, txt, 'logpower_all (alpha_pw_post)');
evalc('G = permu_ttest_permu_corr_BNS(S, Fp, ''same'', out, struct(''band'', ''beta''));');
verifyEqual(tc, cov(G, "logpower_all"), "age, alpha_pw_post, hf_temporal");   % no alpha in 13-30 Hz
evalc('G = permu_ttest_permu_corr_BNS(S, Fp, ''same'', out);');               % no band: as before
verifyEqual(tc, cov(G, "mean_power"), "age, alpha_pw_post, hf_temporal");
end

function test_numeric_codes_as_categories(tc)
% S.categorical_covariates: a site coded 1, 2, 3 as indicators (one per
% value but the smallest) instead of one straight line
[S, F, T] = simulated_study(tc, 20, 15);
T.site = repmat([1; 2; 3; 3], 10, 1);
T.site(5) = NaN;
writetable(T, S.subs_info);
R = read_subject_table(S);
[Z, names] = covariate_matrix(R, {'age', 'site'}, {'site'});
verifyEqual(tc, names, {'age', 'site=2', 'site=3'});
expected = double([R.site == 2, R.site == 3]);
expected(isnan(R.site), :) = NaN;
verifyTrue(tc, isequaln(Z(:, 2:3), expected));
[~, names] = covariate_matrix(R, {'age', 'site'});
verifyEqual(tc, names, {'age', 'site'});                        % not declared: one column
S.covariates = {'age', 'site'};
S.categorical_covariates = {'site'};
G = permu_ttest_permu_corr_BNS(S, F, 'site', fullfile(tc.TestData.tmp, 'out_site'));
verifyTrue(tc, all(contains(G.StatisticalTest, "(age, site=2, site=3)")));
verifyEqual(tc, unique(G.N_A + G.N_B), 39);                     % the recording without a site left out
end

function test_a_covariate_with_one_value_in_a_group(tc)
% a dose of 0 in every control and above 0 in every patient is left out (the
% group effect would rest on extrapolation; power 0.84 without it, 0.20
% with it); a covariate with one value in a group that the other group also
% has (every control female) is kept, and so is the dose when 2 patients
% are unmedicated
rng(17);
group = [zeros(25, 1); ones(15, 1)];
age = 30 + 8 * randn(40, 1);
dose = [zeros(25, 1); 100 + 300 * rand(15, 1)];
male = [zeros(25, 1); mod((1:15)', 2)];
[~, names, note] = usable_covariates([age, dose, male], {'age', 'dose', 'sex=m'}, 'cmp', group);
verifyEqual(tc, names, {'age', 'sex=m'});
verifySubstring(tc, note, 'cmp: covariate(s) left out in these subjects: dose (one value in a group');
verifyWarning(tc, @() usable_covariates([age, dose], {'age', 'dose'}, 'cmp', group), 'permu:covariates');
dose(26:27) = 0;
[~, names] = usable_covariates([age, dose], {'age', 'dose'}, 'cmp', group);
verifyEqual(tc, names, {'age', 'dose'});
[~, names] = usable_covariates([age, dose], {'age', 'dose'}, 'cmp', []);   % correlations: no groups
verifyEqual(tc, names, {'age', 'dose'});
end

function test_partial_correlation_max_over_z_when_n_differ(tc)
% columns of different N (a state missing in many recordings): the max is
% over |z| (each column's t_hc3 converted on its own df, t_to_z, as PALM),
% so that the column with fewer recordings, whose t varies more under the
% null, does not take most of the maxima
rng(16);
n = 40;  x = randn(n, 1);  Y = randn(n, 3);  Y(1:30, 3) = NaN;   % state 3: 10 recordings
o = struct('n_perm', 999, 'seed', 2, 'type', 'Pearson');
[R, D] = perm_partial_corr_maxT(Y, x, [], o);
verifyEqual(tc, D.df, inf(1, 3));                               % z
verifyEqual(tc, D.t_obs, t_to_z(R.t_hc3', R.n' - 2), 'AbsTol', 1e-12);
verifyEqual(tc, R.p_maxT', stepdown_maxT(abs(D.t_obs), abs(D.T)), 'AbsTol', 1e-12);   % step-down max-T on |z|
[~, top] = max(abs(D.T), [], 2);
verifyLessThan(tc, mean(top == 3), 0.45);                       % about a third
R2 = perm_partial_corr_maxT(Y(:, 1:2), x, [], o);
verifyEqual(tc, R2.p_unc, R.p_unc(1:2), 'AbsTol', 1e-12);        % p_unc per column, the same either way
end

function test_correlation_null_heteroscedastic(tc)
% correlation 0 but the spread of the feature growing with the score (SD
% 0.2 + 2|x|), 120 subjects, 400 datasets: about 5% of p < 0.05 with the
% studentised slope (the permutations of r: 21-24% at 20 to 120
% recordings, docs/validation.md)
n = 120;  nsim = 400;  p = zeros(nsim, 1);
for i = 1:nsim
    rs = RandStream('mrg32k3a', 'Seed', 500 + i);
    x = randn(rs, n, 1);
    y = (0.2 + 2 * abs(x)) .* randn(rs, n, 1);
    R = perm_partial_corr_maxT(y, x, [], struct('n_perm', 199, 'seed', i, 'type', 'Pearson'));
    p(i) = R.p_unc;
end
verifyLessThan(tc, abs(mean(p < 0.05) - 0.05), 0.03);
end

function test_wild_bootstrap_null_heteroscedastic(tc)
% the same with 40 subjects and the wild bootstrap (the permutations give
% about 8% there): within 0.03 of 5%; and without heteroscedasticity
n = 40;  nsim = 400;  p = zeros(nsim, 2);
for i = 1:nsim
    rs = RandStream('mrg32k3a', 'Seed', 900 + i);
    x = randn(rs, n, 1);  z = randn(rs, n, 1);
    y = [(0.2 + 2 * abs(x)) .* randn(rs, n, 1), randn(rs, n, 1)] + 0.5 * z;
    R = perm_partial_corr_maxT(y, x + 0.5 * z, z, struct('n_perm', 199, 'seed', i, 'type', 'Pearson', ...
        'method', 'wild_bootstrap'));
    p(i, :) = R.p_unc';
end
verifyLessThan(tc, abs(mean(p < 0.05) - 0.05), [0.03 0.03]);
end

function test_figures_of_tests_not_significant_are_removed(tc)
% figures are drawn for the tests that can be significant (family-wise p
% <= alpha); after the adjustment over families only those of significant
% tests are kept (run_statistics)
[S, F] = simulated_study(tc, 20, 7);
S.figures = true;
out = fullfile(tc.TestData.tmp, 'out_prune');
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'prune', out);
nG = nnz(G.p_maxT_family <= S.alpha);  nC = nnz(C.p_maxT_family <= S.alpha);
verifyGreaterThan(tc, nG, 0);  verifyGreaterThan(tc, nC, 0);
verifyEqual(tc, numel(dir(fullfile(out, 'figures', 'prune_*.png'))), nG + nC);
G.significant = false(height(G), 1);
i = find(G.p_maxT_family <= S.alpha, 1);  G.significant(i) = true;
C.significant = false(height(C), 1);
[k, r] = prune_family_figures(G, out, S.alpha);
verifyEqual(tc, [k, r], [1, nG - 1]);
[k, r] = prune_family_figures(C, out, S.alpha);
verifyEqual(tc, [k, r], [0, nC]);
left = dir(fullfile(out, 'figures', 'prune_*.png'));
verifyEqual(tc, {left.name}, {family_figure_name(G, i)});
end

function test_figures_significant_within_their_family_are_moved(tc)
% S.figures_within_family: the figures of the tests significant within
% their family only (p_maxT_family <= alpha, not significant after the
% adjustment over families) are moved to figures/within_family with the
% same name, those of the significant tests stay; within_family_note
% writes the folder's README.txt (the rule, F and alpha x F); the family
% run again removes its figures there first, and a folder left without
% figures loses its README.txt and is removed
[S, F] = simulated_study(tc, 20, 7);
S.figures = true;
out = fullfile(tc.TestData.tmp, 'out_within');
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'fam', out);
iG = find(G.p_maxT_family <= S.alpha);  iC = find(C.p_maxT_family <= S.alpha);
verifyGreaterThan(tc, numel(iG), 0);  verifyGreaterThan(tc, numel(iC), 0);   % the planted effects (other
                                                   % states reach it by chance or not): one kept, the rest moved
G.significant = false(height(G), 1);  G.significant(iG(1)) = true;
C.significant = false(height(C), 1);
[k, r, m] = prune_family_figures(G, out, S.alpha, true);
verifyEqual(tc, [k, r, m], [1, 0, numel(iG) - 1]);
[k, r, m] = prune_family_figures(C, out, S.alpha, true);
verifyEqual(tc, [k, r, m], [0, 0, numel(iC)]);
left = dir(fullfile(out, 'figures', 'fam_*.png'));
verifyEqual(tc, {left.name}, {family_figure_name(G, iG(1))});
wf = fullfile(out, 'figures', 'within_family');
moved = dir(fullfile(wf, 'fam_*.png'));
expected = [arrayfun(@(r) family_figure_name(G, r), iG(2:end)', 'UniformOutput', false), ...
    arrayfun(@(r) family_figure_name(C, r), iC', 'UniformOutput', false)];
verifyEqual(tc, sort({moved.name}), sort(expected));
fams = table(66, 'VariableNames', {'F'});
within_family_note(wf, 'statistics', S.alpha, fams);
txt = regexprep(fileread(fullfile(wf, 'README.txt')), '\s+', ' ');
verifySubstring(tc, txt, 'p_maxT_family) is at most 0.05');
verifySubstring(tc, txt, 'F = 66 families');
verifySubstring(tc, txt, 'alpha x F = 3.3');
verifySubstring(tc, txt, 'exploratory');
permu_ttest_permu_corr_BNS(S, F, 'fam', out);      % the family again: none left from the earlier run
verifyEmpty(tc, dir(fullfile(wf, 'fam_*.png')));
within_family_note(wf, '', S.alpha, fams);         % no figure: the README.txt and the folder removed
verifyFalse(tc, isfolder(wf));
end

function test_features_only_writes_the_features_and_tests_nothing(tc)
% S.statistical_analysis = false: the family's features written
% (features_<family>.csv, with all the columns of F), empty results, the
% tables and figures of an earlier run of the family removed, the subject
% table not read; the family with tests again removes that features file
[S, F] = simulated_study(tc, 20, 7);
S.figures = true;
out = fullfile(tc.TestData.tmp, 'out_features_only');
permu_ttest_permu_corr_BNS(S, F, 'fo', out);                    % an earlier run, with tests
verifyTrue(tc, isfile(fullfile(out, 'fo_group_comparison.csv')));
verifyNotEmpty(tc, dir(fullfile(out, 'figures', 'fo_*.png')));
Sf = S;  Sf.statistical_analysis = false;
Sf.subs_info = fullfile(tc.TestData.tmp, 'no_such_table.csv');  % not read
Fc = F;  Fc.covariate = 0.5 * Fc.value;  Fc.covariate_name = repmat("x", height(Fc), 1);
txt = evalc('[G, C] = permu_ttest_permu_corr_BNS(Sf, Fc, ''fo'', out);');
verifySubstring(tc, txt, 'fo: features only');
verifyEmpty(tc, G);  verifyEmpty(tc, C);
W = readtable(fullfile(out, 'features_fo.csv'), 'TextType', 'string', 'Delimiter', ',');
verifyEqual(tc, W.Properties.VariableNames, Fc.Properties.VariableNames);
verifyEqual(tc, [W.id, W.feature, W.covariate_name], [Fc.id, Fc.feature, Fc.covariate_name]);
verifyEqual(tc, [W.state, W.value, W.covariate], [Fc.state, Fc.value, Fc.covariate], 'AbsTol', 1e-12);
verifyFalse(tc, isfile(fullfile(out, 'fo_group_comparison.csv')) || isfile(fullfile(out, 'fo_correlations.csv')));
verifyEmpty(tc, dir(fullfile(out, 'figures', '**', 'fo_*.png')));
permu_ttest_permu_corr_BNS(S, F, 'fo', out);                    % with tests again
verifyFalse(tc, isfile(fullfile(out, 'features_fo.csv')));
verifyTrue(tc, isfile(fullfile(out, 'fo_group_comparison.csv')));
end

function test_sample_sizes_use_the_covariates_each_comparison_can_use(tc)
% a dose missing for every control: the test leaves it out, the check
% counted it (15 and 0, NOT TESTABLE, where the test ran 15 against 15);
% a comparison of 15 against 4 gets the note on unequal groups; a numeric
% covariate with 3 whole values not declared categorical gets a warning
S = tc.TestData.S;
ids = [compose("CASE_%03d", (1:15)'); compose("CTRL_%03d", (1:15)')];
T = table(ids, [repmat("patient", 15, 1); repmat("control", 15, 1)], 30 + 5 * randn(30, 1), ...
    [100 + 100 * rand(15, 1); nan(15, 1)], repmat([1; 2; 3], 10, 1), [zeros(15, 1); (1:15)' > 11], ...
    'VariableNames', {'ID', 'group', 'age', 'CPZ', 'site', 'few'});
S.subs_info = fullfile(tc.TestData.tmp, 'sizes.csv');
writetable(T, S.subs_info);
S.spectral_profile = false;  S.iaf_used = false;
S.comparisons = struct('name', {'patient - control', 'patient - control few'}, 'A', {{'group', '==', 'patient'}, {'group', '==', 'patient'}}, ...
    'B', {{'group', '==', 'control'}, {'group', '==', 'control'; 'few', '==', 1}});
S.covariates = {'age', 'CPZ', 'site'};
S.correlations = S.correlations([]);  S.covariate_sets = S.covariate_sets([]);
verifyWarning(tc, @() sizes_quietly(S, ids), 'check_sample_sizes:categorical');
w = warning('off', 'check_sample_sizes:categorical');  cw = onCleanup(@() warning(w));
[txt, r] = evalc('check_sample_sizes(S, ids)');
verifyEqual(tc, r.n', ["15 + 15", "15 + 4"]);
verifyEqual(tc, r.testable', [true, true]);
verifyEqual(tc, r.needed', [6, 6]);                              % age and site: 2 + 4
verifySubstring(tc, txt, 'CPZ (missing in a group)');
verifySubstring(tc, txt, 'groups of 15 and 4 (one at least 3 times the other)');
S.categorical_covariates = {'site'};
[~, r] = evalc('check_sample_sizes(S, ids)');
verifyEqual(tc, r.needed', [7, 7]);                              % site=2, site=3
end

function test_subject_table_is_checked_before_stage_1(tc)
% check_subject_table (run_full_pipeline, before stage 1): recordings
% without a row, rows without a recording, groups, columns; errors when
% nothing fits
S = tc.TestData.S;
d = fullfile(tc.TestData.tmp, 'preflight');
mkdir(fullfile(d, 'data'));
names = [compose("CASE_%03d", (1:4)'); compose("CTRL_%03d", (1:4)'); "XYZ_001"];
for name = names'
    writelines("x", fullfile(d, 'data', name + "_eo_ready.set"));
end
S.data = fullfile(d, 'data');  S.file_pattern = {'*_eo_ready.set'};  S.id_regexp = '^(.+?)_eo_ready$';
S.results = fullfile(d, 'results');
S.spectral_profile = false;  S.iaf_used = false;
T = table([names(1:8); "CTRL_099"], [repmat("patient", 4, 1); repmat("control", 4, 1); "control"], (21:29)', ...
    'VariableNames', {'ID', 'group', 'age'});
S.subs_info = fullfile(d, 'subjects.csv');
writetable(T, S.subs_info);
S.correlations = S.correlations([]);  S.covariate_sets = S.covariate_sets([]);
[txt, r] = evalc('check_subject_table(S)');
verifyEqual(tc, r.no_row, "XYZ_001");
verifyEqual(tc, r.no_recording, "CTRL_099");
verifyEqual(tc, r.n_group, [4, 4]);                              % S.groups = {'control', 'patient'}
verifyEqual(tc, r.sizes.n, "4 + 4");
verifySubstring(tc, txt, '9 recordings, 8 with a row; without a row (left out of the group analyses): XYZ_001');
S2 = S;  S2.comparisons(1).A = {'group', '==', 'patient'; 'dose', '>', 0};
verifyError(tc, @() preflight_quietly(S2), 'check_subject_table:column');
S2 = S;  S2.covariates = {'age', 'education'};
verifyError(tc, @() preflight_quietly(S2), 'check_subject_table:column');
S2 = S;  S2.covariates = {'age', 'alpha_pw_post'};              % never made (S.spectral_profile = false): an error
verifyError(tc, @() preflight_quietly(S2), 'check_subject_table:column');
S2.spectral_profile = true;                                      % made by the pipeline later: not an error
txt = evalc('check_subject_table(S2)');
verifySubstring(tc, txt, 'alpha_pw_post made later by the pipeline');
S2 = S;  S2.covariates = {'age', 'IAF'};  S2.iaf_used = true;    % the IAF of stage 1 (bands anchored on it)
txt = evalc('check_subject_table(S2)');
verifySubstring(tc, txt, 'IAF made later by the pipeline');
S2 = S;                                                          % a covariate set naming an absent column:
S2.correlations = struct('name', 'ages', 'columns', '^age$', 'subjects', {{}}, 'covariates', {{}}, ...
    'zero_as_missing', false);                                   % stops, as a correlation set's covariate
S2.covariate_sets = struct('name', 'adjusted', 'correlations', 'ages', 'covariates', {{'education'}}, 'columns', '');
try
    preflight_quietly(S2);
    verifyFail(tc, 'a covariate set with an absent column did not stop');
catch err
    verifyEqual(tc, err.identifier, 'check_subject_table:column');
    verifySubstring(tc, err.message, 'education');
    verifySubstring(tc, err.message, 'S.covariate_sets');
end
S2 = S;  S2.groups = {'P', 'C'};
verifyError(tc, @() preflight_quietly(S2), 'check_subject_table:groups');
S2 = S;
writetable(table("nobody", "control", 30, 'VariableNames', {'ID', 'group', 'age'}), fullfile(d, 'none.csv'));
S2.subs_info = fullfile(d, 'none.csv');
verifyError(tc, @() preflight_quietly(S2), 'check_subject_table:none');
end

function r = preflight_quietly(S) %#ok<INUSD> (used by evalc)
[~, r] = evalc('check_subject_table(S)');
end

function r = sizes_quietly(S, ids) %#ok<INUSD> (used by evalc)
[~, r] = evalc('check_sample_sizes(S, ids)');
end

function test_families_counted_before_the_tests(tc)
% before the tests the statistics count the families, at most: each
% feature family times the comparisons and the correlation sets with a
% numeric score that is not their covariate (family_units; the static
% families of a matrix and measure: test_static_decisions)
S = struct('comparisons', struct('name', {'a', 'b'}), 'id_column', 'id', 'group_column', 'group', ...
    'correlations', struct('name', {'scores', 'labels', 'none'}, 'columns', {'^score', '^label', '^nothing'}, ...
    'covariates', {{'age'}, {}, {}}), ...
    'covariate_sets', struct('name', {'scores adjusted', 'no such set'}, 'correlations', {'scores', 'absent'}, ...
    'covariates', {{'age', 'score_b'}, {'age'}}));
T = table(["s1"; "s2"], ["p"; "c"], [30; 40], [1; 2], [3; 4], ["x"; "y"], ...
    'VariableNames', {'id', 'group', 'age', 'score_a', 'score_b', 'label_a'});
verifyEqual(tc, family_units(S, T), 2 + 1 + 1);       % 'labels': no numeric score; 'none': no column
verifyEqual(tc, family_units(S, []), 2);               % no subject table: the comparisons
S2 = S;
S2.covariate_sets = struct('name', 'scores as covariates', 'correlations', 'scores', ...
    'covariates', {{'score_a', 'score_b'}});
verifyEqual(tc, family_units(S2, T), 2 + 1);           % its only scores are its covariates
end

function test_nbs_over_the_run(tc)
% Benjamini-Hochberg over the components of every NBS of a
% run (q_run), added to each NBS_<matrix>.csv and returned in one table
d = tempname;  c = onCleanup(@() rmdir(d, 's'));
mkdir(fullfile(d, 'eloreta_alpha_wpli'));  mkdir(fullfile(d, 'eloreta_theta_wpli'));
writetable(table(["P - C"; "P - C"], [12; 5], [0.004; 0.03], 'VariableNames', {'comparison', 'edges', 'p_both'}), ...
    fullfile(d, 'eloreta_alpha_wpli', 'NBS_full.csv'));
writetable(table("P - C", 7, 0.2, 'VariableNames', {'comparison', 'edges', 'p_both'}), ...
    fullfile(d, 'eloreta_theta_wpli', 'NBS_full.csv'));
writetable(table("P - C", 'VariableNames', {'comparison'}), fullfile(d, 'eloreta_theta_wpli', 'NBS_window_mean.csv'));
lastwarn('');
[~, Q] = evalc('nbs_run_q(d, 0.05)');
[~, id] = lastwarn();
verifyEqual(tc, id, 'nbs_run_q:no_p_both');                % the window-mean file: a row, no p_both
verifyEqual(tc, height(Q), 3);
verifyEqual(tc, sort(Q.q_run), sort(fdr_bh([0.004; 0.03; 0.2])), 'AbsTol', 1e-12);
X = readtable(fullfile(d, 'eloreta_alpha_wpli', 'NBS_full.csv'));
verifyEqual(tc, X.q_run, [0.012; 0.045], 'AbsTol', 1e-12);
verifyFalse(tc, ismember('q_run', readtable(fullfile(d, 'eloreta_theta_wpli', 'NBS_window_mean.csv')).Properties.VariableNames));
verifyEqual(tc, height(nbs_run_q(fullfile(d, 'none'), 0.05)), 0);
end
