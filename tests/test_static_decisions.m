function tests = test_static_decisions
%TEST_STATIC_DECISIONS Decision paths of the statistics: families, NBS over the run, family counts, spin test, covariates, NBS size, default static run.
%   From the pipeline folder:  results = runtests('tests/test_static_decisions.m')
%   Small inputs made here, with the expected numbers worked out by hand in
%   the comments or computed directly in the test (seconds): the adjustment
%   over families (family_adjust), the Benjamini-Hochberg q of the NBS
%   components over a run (nbs_run_q), the families counted before the
%   tests (family_units, set_scales), the spin permutations, the coding and
%   choice of covariates (covariate_matrix, usable_covariates), the NBS
%   component size 'intensity' and the Benjamini-Hochberg q (fdr_bh). The
%   last test runs stage 1 and the statistics of the window-mean static
%   configuration (the four feature families) on simulated recordings
%   (minutes). Also: the resolution of the permutations (resolution_note),
%   the static families planned, the subject IDs matched to the
%   recordings ignoring case and leading zeros, the subject tables with
%   one row per subject and columns per time point, and the example settings
%   of each design (examples/).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
S = setup_toolboxes(static_test_settings());
tc.TestData.root = root;
tc.TestData.S = S;
tc.TestData.out = tempname;
mkdir(tc.TestData.out);                                     % for the tests that write into it directly
end

function teardownOnce(tc)
if ~isfield(tc.TestData, 'out'), return; end                % setupOnce stopped before its end
if isfolder(tc.TestData.out), rmdir(tc.TestData.out, 's'); end
end

%% Adjustment over families (family_adjust)
function test_fdr_bh_equals_mafdr(tc)
% fdr_bh against MATLAB's Benjamini-Hochberg (mafdr, Bioinformatics Toolbox)
assumeNotEmpty(tc, which('mafdr'), 'Bioinformatics Toolbox not installed');
rs = RandStream('mrg32k3a', 'Seed', 5);
p = [rand(rs, 200, 1) .^ 3; 0.01; 0.01; 1];            % small p, ties and a 1
verifyEqual(tc, fdr_bh(p), mafdr(p, 'BHFDR', true), 'AbsTol', 1e-14);
pn = p;  pn([3 50]) = NaN;
q = fdr_bh(pn);
verifyTrue(tc, all(isnan(q([3 50]))));
ok = ~isnan(pn);
verifyEqual(tc, q(ok), mafdr(pn(ok), 'BHFDR', true), 'AbsTol', 1e-14);
end

function test_family_adjust_selection_and_p_bb(tc)
% five families as run_statistics passes them (one table per feature
% family and kind; a family is tag | feature family | comparison or
% correlation set, so one table can hold two). By hand: family_p 0.002
% (A), 0.02 (B), 0.04 (C), 0.6 (D), NaN (E, no test); F = 4 (E has no
% family_p); Benjamini-Hochberg over 0.002 0.02 0.04 0.6: 4 p / rank =
% 0.008 0.04 0.0533 0.6, already increasing, so these are the family_q;
% A and B selected (C's family_p is below alpha, its q is not), R = 2;
% p_bb = min(1, p_maxT_family x 4 / 2): A 0.004 0.02 0.6, B 0.04 and
% 1.4 capped at 1; NaN in the families not selected
G1 = table(["P - C"; "P - C"; "P - C"; "Q - C"; "Q - C"], [0.0005; 0.004; 0.1; 0.006; 0.3], ...
    [0.002; 0.01; 0.3; 0.02; 0.7], [0.002; 0.002; 0.002; 0.02; 0.02], [0.0015; 0.006; 0.1; 0.012; 0.3], ...
    'VariableNames', {'Comparison', 'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
C1 = table(["Scores"; "Scores"], [0.01; 0.5], [0.04; 0.9], [0.04; 0.04], [0.02; 0.5], ...
    'VariableNames', {'CorrelationSet', 'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
G2 = table(["P - C"; "P - C"; "P - C"; "Q - C"; "Q - C"], [0.2; 0.5; 0.7; NaN; NaN], ...
    [0.6; 0.8; 0.95; NaN; NaN], [0.6; 0.6; 0.6; NaN; NaN], [0.7; 0.7; 0.7; NaN; NaN], ...
    'VariableNames', {'Comparison', 'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
fam = {"t | static_GT | " + G1.Comparison, "t | static_GT | " + C1.CorrelationSet + " (correlations)", ...
    "t | static_networks | " + G2.Comparison};
[T, fams] = verifyWarningFree(tc, @() family_adjust({G1, C1, G2}, fam, 0.05));
verifyEqual(tc, fams.family, ["t | static_GT | P - C"; "t | static_GT | Q - C"; ...
    "t | static_GT | Scores (correlations)"; "t | static_networks | P - C"; "t | static_networks | Q - C"]);
verify_values(tc, fams.family_p, [0.002; 0.02; 0.04; 0.6; NaN]);
verify_values(tc, fams.family_q, [0.008; 0.04; 0.16 / 3; 0.6; NaN]);
verifyEqual(tc, fams.family_selected, [true; true; false; false; false]);
verifyEqual(tc, [fams.F, fams.R], repmat([4, 2], 5, 1));
verifyEqual(tc, fams.family_test, repmat("max-statistic", 5, 1));
verifyEqual(tc, fams.n_tests, [3; 2; 2; 3; 0]);
verifyEqual(tc, fams.n_q_fdr, [2; 1; 1; 0; 0]);               % q_fdr <= alpha: described, not decided
verifyEqual(tc, fams.n_significant, [2; 1; 0; 0; 0]);         % a selected family has a significant test
verify_values(tc, T{1}.p_bb, [0.004; 0.02; 0.6; 0.04; 1]);
verifyEqual(tc, T{1}.significant, [true; true; false; true; false]);
verify_values(tc, T{1}.family_q, [0.008; 0.008; 0.008; 0.04; 0.04]);
verifyEqual(tc, T{1}.family_selected, true(5, 1));
verifyTrue(tc, all(isnan(T{2}.p_bb)) && all(isnan(T{3}.p_bb)));
verifyFalse(tc, any(T{2}.significant) || any(T{3}.significant));
verify_values(tc, T{3}.family_p, [0.6; 0.6; 0.6; NaN; NaN]);
verifyFalse(tc, ismember('q_bb', T{1}.Properties.VariableNames));
verifyFalse(tc, ismember('family_p_mc_low', fams.Properties.VariableNames));   % without n_perm: no interval
end

function test_family_adjust_step_up_and_none_selected(tc)
% Benjamini-Hochberg is step-up: family_p 0.01 0.02 0.03 0.04 give
% 4 p / rank = 0.04 for all four, so all are selected (Bonferroni over
% the families would keep the first only); R = F, so p_bb = p_maxT_family.
% Then family_p 0.3 and 0.6: none selected (R = 0), every p_bb NaN, no
% test significant, and no division by R = 0 warns
fp = [0.01; 0.02; 0.03; 0.04];
tabs = cell(1, 4);  fam = cell(1, 4);
for f = 1:4
    tabs{f} = table([fp(f) / 2; 0.3], [fp(f); 0.5], [fp(f); fp(f)], [fp(f); 0.3], ...
        'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
    fam{f} = repmat("family " + f, 2, 1);
end
[T, fams] = family_adjust(tabs, fam, 0.05);
verify_values(tc, fams.family_q, repmat(0.04, 4, 1));
verifyEqual(tc, fams.family_selected, true(4, 1));
verifyEqual(tc, [fams.F(1), fams.R(1)], [4, 4]);
for f = 1:4
    verify_values(tc, T{f}.p_bb, [fp(f); 0.5]);
    verifyEqual(tc, T{f}.significant, [true; false]);
end
tabs{1}.family_p(:) = 0.3;  tabs{1}.p_maxT_family = [0.3; 0.5];
tabs{2}.family_p(:) = 0.6;  tabs{2}.p_maxT_family = [0.6; 0.9];
[T, fams] = verifyWarningFree(tc, @() family_adjust(tabs([1 2]), {["A"; "A"], ["B"; "B"]}, 0.05));
verify_values(tc, fams.family_q, [0.6; 0.6]);
verifyEqual(tc, [fams.F, fams.R], [2 0; 2 0]);
verifyTrue(tc, all(isnan([T{1}.p_bb; T{2}.p_bb])));
verifyFalse(tc, any([T{1}.significant; T{2}.significant]));
verifyEqual(tc, fams.n_significant, [0; 0]);
end

function test_family_adjust_simes_branch(tc)
% tables without p_maxT_family and family_p (made otherwise) beside a
% max-statistic family. By hand: S1 (p 0.01 0.04 0.5, and a NaN left
% out) has Simes p min(3 x 0.01 / 1, 3 x 0.04 / 2, 3 x 0.5 / 3) = 0.03,
% S2 (0.3 0.9) min(0.6, 0.9) = 0.6; with M (family_p 0.001), F = 3 and
% Benjamini-Hochberg over 0.001 0.03 0.6 gives 0.003 0.045 0.6: M and S1
% selected, R = 2, F / R = 1.5. M: p_bb = p_maxT_family x 1.5; S1: q_bb =
% q_fdr x 1.5 (FDR within the family), no p_bb; S2: q_bb NaN
M = table([0.0002; 0.05], [0.001; 0.2], [0.001; 0.001], [0.0004; 0.05], ...
    'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
S1 = table([0.01; 0.04; 0.5; NaN], [0.03; 0.06; 0.5; NaN], 'VariableNames', {'p_unc', 'q_fdr'});
S2 = table([0.3; 0.9], [0.6; 0.9], 'VariableNames', {'p_unc', 'q_fdr'});
[T, fams] = family_adjust({M, S1, S2}, {["M"; "M"], repmat("S1", 4, 1), ["S2"; "S2"]}, 0.05, 999);
verifyEqual(tc, fams.family_test, ["max-statistic"; "Simes"; "Simes"]);
verify_values(tc, fams.family_p, [0.001; 0.03; 0.6]);
verify_values(tc, fams.family_q, [0.003; 0.045; 0.6]);
verifyEqual(tc, fams.family_selected, [true; true; false]);
verifyEqual(tc, [fams.F(1), fams.R(1)], [3, 2]);
verifyEqual(tc, fams.n_tests, [2; 3; 2]);
verify_values(tc, T{1}.p_bb, [0.0015; 0.3]);
verifyEqual(tc, T{1}.significant, [true; false]);
verify_values(tc, T{2}.q_bb(1:3), [0.045; 0.09; 0.75]);     % (the row without p: next test)
verifyEqual(tc, T{2}.significant, [true; false; false; false]);
verifyFalse(tc, ismember('p_bb', T{2}.Properties.VariableNames));
verifyTrue(tc, all(isnan(T{3}.q_bb)) && ~any(T{3}.significant));
verifyEqual(tc, fams.n_significant, [1; 1; 0]);
verifyTrue(tc, isnan(fams.family_p_mc_low(2)) && isnan(fams.family_p_mc_high(3)));   % Simes: no interval
verifyEqual(tc, fams.family_p_mc_low(1), 0);                 % M: none of 999 permutations reached it
end

function test_family_adjust_row_without_p_in_selected_family(tc)
% a test without a p-value (a row of NaN: too few subjects for it,
% perm_ancova_maxT) in a selected family gets no p_bb (NaN), as the
% tests of the families not selected do. By hand: A (max-statistic,
% family_p 0.002) and B (Simes over its one p, 0.001) give
% Benjamini-Hochberg q 0.002 and 0.002: both selected, R = F = 2, so
% p_bb (A) = p_maxT_family and q_bb (B) = q_fdr: 0.002 and 0.001 in
% their first row, NaN in the second (MATLAB's min(1, NaN) is 1 without
% 'includenan')
A = table([0.001; NaN], [0.002; NaN], [0.002; 0.002], [0.002; NaN], ...
    'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
B = table([0.001; NaN], [0.001; NaN], 'VariableNames', {'p_unc', 'q_fdr'});
[T, fams] = family_adjust({A, B}, {["A"; "A"], ["B"; "B"]}, 0.05);
verifyEqual(tc, fams.family_selected, [true; true]);
verifyEqual(tc, fams.n_tests, [1; 1]);
verifyEqual(tc, [T{1}.significant; T{2}.significant], [true; false; true; false]);
verify_values(tc, T{1}.p_bb, [0.002; NaN]);
verify_values(tc, T{2}.q_bb, [0.001; NaN]);
end

function test_family_adjust_bonferroni_over_parts(tc)
% one family put together from two tables of different family_p (0.004
% and 0.01; not done by the pipeline): Bonferroni over its 2 parts,
% family_p = 2 x 0.004 = 0.008, and p_bb = p_maxT_family x 2 x F / R.
% With Y (family_p 0.5), F = 2: Benjamini-Hochberg over 0.008 0.5 gives
% 0.016 0.5, X selected alone (R = 1): p_bb = p x 2 x 2 = 0.016 0.4 in
% the first table, 0.04 in the second. No Monte Carlo interval for a
% family of two parts; Y's from its count, 499 of 999 permutations
X1 = table([0.001; 0.02], [0.004; 0.1], [0.004; 0.004], [0.002; 0.02], ...
    'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
X2 = table(0.003, 0.01, 0.01, 0.003, 'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
Y = table([0.4; 0.6], [0.5; 0.8], [0.5; 0.5], [0.6; 0.6], ...
    'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
[T, fams] = family_adjust({X1, X2, Y}, {["X"; "X"], "X", ["Y"; "Y"]}, 0.05, 999);
verifyEqual(tc, fams.family, ["X"; "Y"]);
verify_values(tc, fams.family_p, [0.008; 0.5]);
verify_values(tc, fams.family_q, [0.016; 0.5]);
verifyEqual(tc, [fams.F(1), fams.R(1)], [2, 1]);
verifyEqual(tc, fams.n_tests, [3; 2]);
verify_values(tc, T{1}.p_bb, [0.016; 0.4]);
verify_values(tc, T{2}.p_bb, 0.04);
verifyEqual(tc, [T{1}.significant; T{2}.significant], [true; false; true]);
verifyTrue(tc, all(isnan(T{3}.p_bb)));
verifyEqual(tc, fams.n_significant, [2; 0]);
verifyTrue(tc, isnan(fams.family_p_mc_low(1)) && isnan(fams.family_p_mc_high(1)));
verifyEqual(tc, binocdf(499, 999, fams.family_p_mc_high(2)), 0.025, 'AbsTol', 1e-8);
verifyEqual(tc, 1 - binocdf(498, 999, fams.family_p_mc_low(2)), 0.025, 'AbsTol', 1e-8);
end

function test_family_adjust_monte_carlo_interval(tc)
% with n_perm, the 95% Clopper-Pearson interval of each family_p = (1 +
% x) / (n_perm + 1), x permutations at least as extreme, checked against
% its definition with the binomial distribution: P(X >= x | low) = 0.025
% and P(X <= x | high) = 0.025 (X of n_perm draws), low = 0 when x = 0
% and high = 1 when x = n_perm; NaN for a family without family_p
n = 999;
x = [0; 1; 19; 599; 999];
fp = (1 + x) / (n + 1);                                      % 0.001 0.002 0.02 0.6 1
tabs = cell(1, 6);  fam = cell(1, 6);
for f = 1:5
    tabs{f} = table(fp(f), fp(f), fp(f), fp(f), 'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
    fam{f} = "family " + f;
end
tabs{6} = table(NaN, NaN, NaN, NaN, 'VariableNames', {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr'});
fam{6} = "family without a test";
[~, fams] = family_adjust(tabs, fam, 0.05, n);
lo = fams.family_p_mc_low;  hi = fams.family_p_mc_high;
verifyEqual(tc, lo(1), 0);
verifyEqual(tc, hi(5), 1);
for f = 2:5
    verifyEqual(tc, 1 - binocdf(x(f) - 1, n, lo(f)), 0.025, 'AbsTol', 1e-8);
end
for f = 1:4
    verifyEqual(tc, binocdf(x(f), n, hi(f)), 0.025, 'AbsTol', 1e-8);
end
verifyTrue(tc, all(lo(1:5) <= x / n & x / n <= hi(1:5)));
verifyTrue(tc, isnan(lo(6)) && isnan(hi(6)));
end

%% NBS over the run (nbs_run_q)
function test_nbs_q_over_the_run(tc)
% Benjamini-Hochberg over the components of every NBS of a run (all its
% NBS_<matrix>.csv, in every folder): p_both 0.03 0.2 (alpha) and 0.004
% (theta) give, by hand, 3 p / rank = 0.012 (0.004), 0.045 (0.03), 0.2:
% q_run 0.045 0.2 and 0.012 written into each file. A file with
% components but no p_both (with a warning) and a table of edges (not
% NBS_*) are left as they are; an NBS without components (header only, as
% compute_NBS_analysis writes it) adds none but gets the column; a second
% call replaces q_run
d = fullfile(tc.TestData.out, 'nbs_run');
mkdir(fullfile(d, 'eloreta_alpha_wpli'));  mkdir(fullfile(d, 'eloreta_beta_wpli'));  mkdir(fullfile(d, 'eloreta_theta_wpli'));
vars = {'comparison', 'contrast', 'component', 'n_edges', 'n_nodes', 'p', 'p_both', 'regions'};
writetable(table(["P - C"; "P - C"], ["P > C"; "C > P"], [1; 1], [12; 3], [9; 4], [0.015; 0.1], [0.03; 0.2], ...
    ["a; b"; "c; d"], 'VariableNames', vars), fullfile(d, 'eloreta_alpha_wpli', 'NBS_full.csv'));
writetable(cell2table(cell(0, numel(vars)), 'VariableNames', vars), fullfile(d, 'eloreta_alpha_wpli', 'NBS_window_mean.csv'));
writetable(table("x", "y", 0.001, 'VariableNames', {'region_a', 'region_b', 'p_both'}), ...
    fullfile(d, 'eloreta_alpha_wpli', 'edges_P_C_full.csv'));
writetable(table("P - C", "P > C", 1, 'VariableNames', {'comparison', 'contrast', 'component'}), ...
    fullfile(d, 'eloreta_beta_wpli', 'NBS_full.csv'));
writetable(table("P - C", "P > C", 1, 30, 14, 0.002, 0.004, "e; f", 'VariableNames', vars), ...
    fullfile(d, 'eloreta_theta_wpli', 'NBS_full.csv'));
lastwarn('');
[txt, Q] = evalc('nbs_run_q(d, 0.05)');
verifySubstring(tc, txt, 'NBS over the run: 3 component(s) in 4 analysis file(s); 2 with q_run <= 0.05');
[~, id] = lastwarn();
verifyEqual(tc, id, 'nbs_run_q:no_p_both');                % the beta file: one component, no p_both
verifyEqual(tc, height(Q), 3);
verifyEqual(tc, Q.Properties.VariableNames(1:2), {'folder', 'file'});
verifyEqual(tc, sortrows(Q(:, {'folder', 'p_both', 'q_run'}), 'p_both'), ...
    table(["eloreta_theta_wpli"; "eloreta_alpha_wpli"; "eloreta_alpha_wpli"], [0.004; 0.03; 0.2], [0.012; 0.045; 0.2], ...
    'VariableNames', {'folder', 'p_both', 'q_run'}), 'AbsTol', 1e-12);
A = readtable(fullfile(d, 'eloreta_alpha_wpli', 'NBS_full.csv'), 'TextType', 'string');
verifyEqual(tc, A.q_run, [0.045; 0.2], 'AbsTol', 1e-12);
B = readtable(fullfile(d, 'eloreta_theta_wpli', 'NBS_full.csv'), 'TextType', 'string');
verifyEqual(tc, B.q_run, 0.012, 'AbsTol', 1e-12);
E = readtable(fullfile(d, 'eloreta_alpha_wpli', 'NBS_window_mean.csv'));
verifyEqual(tc, height(E), 0);
verifyTrue(tc, ismember('q_run', E.Properties.VariableNames));
verifyFalse(tc, ismember('q_run', readtable(fullfile(d, 'eloreta_beta_wpli', 'NBS_full.csv')).Properties.VariableNames));
verifyFalse(tc, ismember('q_run', readtable(fullfile(d, 'eloreta_alpha_wpli', 'edges_P_C_full.csv')).Properties.VariableNames));
[~, Q2] = evalc('nbs_run_q(d, 0.05)');                      % again: the same q, one column q_run
verifyEqual(tc, sortrows(Q2.q_run), [0.012; 0.045; 0.2], 'AbsTol', 1e-12);
A = readtable(fullfile(d, 'eloreta_alpha_wpli', 'NBS_full.csv'));
verifyEqual(tc, nnz(startsWith(A.Properties.VariableNames, 'q_run')), 1);
verifyEqual(tc, height(nbs_run_q(fullfile(d, 'none'), 0.05)), 0);   % no NBS folder
d0 = fullfile(tc.TestData.out, 'nbs_run_without_p');      % no p_both anywhere: no q, only the warning
mkdir(fullfile(d0, 'a'));
writetable(table("P - C", "P > C", 1, 'VariableNames', {'comparison', 'contrast', 'component'}), ...
    fullfile(d0, 'a', 'NBS_full.csv'));
lastwarn('');
[txt, Q0] = evalc('nbs_run_q(d0, 0.05)');
verifyEqual(tc, height(Q0), 0);
verifyFalse(tc, contains(txt, 'NBS over the run'));
[~, id] = lastwarn();
verifyEqual(tc, id, 'nbs_run_q:no_p_both');
end

function test_nbs_q_delimiter_given(tc)
% an NBS file with more spaces (labels, region lists) than commas: the
% automatic detection of readtable (R2024b, R2026a) takes the space as the
% delimiter and line 2 as the header, so the file had no p_both and its
% components were left out of q_run without a message. Read with the
% comma given, all 4 + 1 components count. By hand: p_both sorted 0.0208
% 0.0548 0.1176 0.5711 1, times 5 / rank: q 0.104 0.137 0.196 0.713875 1
vars = {'comparison', 'contrast', 'component', 'n_edges', 'n_nodes', 'p', 'p_both', 'regions'};
d = fullfile(tc.TestData.out, 'nbs_spaces');
mkdir(fullfile(d, 'eloreta_theta_wpli'));
f = fullfile(d, 'eloreta_theta_wpli', 'NBS_full.csv');
writetable(table(repmat("P - C", 4, 1), repmat("P > C", 4, 1), (1:4)', [2; 11; 1; 5], [3; 9; 2; 6], ...
    [0.2855; 0.0104; 0.6293; 0.0588], [0.5711; 0.0208; 1; 0.1176], ...
    ["a L; b R; c R"; "d L; d R; e L; e R; f R; g L; g R; h R; i L"; "j R; k R"; "l R; m L; m R; h L; i R; n R"], ...
    'VariableNames', vars), f);
writetable(table("P - C", "P > C", 1, 6, 7, 0.0274, 0.0548, "a L; o R", 'VariableNames', vars), ...
    fullfile(d, 'eloreta_theta_wpli', 'NBS_window_mean.csv'));
lastwarn('');
[txt, Q] = evalc('nbs_run_q(d, 0.05)');
verifySubstring(tc, txt, 'NBS over the run: 5 component(s) in 2 analysis file(s); 0 with q_run <= 0.05');
[~, id] = lastwarn();
verifyEmpty(tc, id);                                       % no renamed headers, no file left out
verifyEqual(tc, sort(Q.q_run), [0.104; 0.137; 0.196; 0.713875; 1], 'AbsTol', 1e-12);
A = readtable(f, 'FileType', 'text', 'Delimiter', ',', 'TextType', 'string');
verifyEqual(tc, A.q_run, [0.713875; 0.104; 1; 0.196], 'AbsTol', 1e-12);
verifyEqual(tc, A.regions(2), "d L; d R; e L; e R; f R; g L; g R; h R; i L");
end

function test_nbs_q_one_component(tc)
% a run with one component in all and a file without components (header
% only), in both orders (NBS_full.csv is read before
% NBS_window_mean.csv): the single q_run equals its p_both (0.03) and the
% header-only file gets the column, with no rows
vars = {'comparison', 'contrast', 'component', 'n_edges', 'n_nodes', 'p', 'p_both', 'regions'};
one = table("P - C", "P > C", 1, 12, 9, 0.015, 0.03, "a; b", 'VariableNames', vars);
none = cell2table(cell(0, numel(vars)), 'VariableNames', vars);
files = {'NBS_full.csv', 'NBS_window_mean.csv'};
for order = 1:2
    d = fullfile(tc.TestData.out, sprintf('nbs_one_component_%d', order));
    mkdir(fullfile(d, 'eloreta_alpha_wpli'));
    writetable(one, fullfile(d, 'eloreta_alpha_wpli', files{order}));
    writetable(none, fullfile(d, 'eloreta_alpha_wpli', files{3 - order}));
    [txt, Q] = evalc('nbs_run_q(d, 0.05)');
    verifySubstring(tc, txt, 'NBS over the run: 1 component(s) in 2 analysis file(s); 1 with q_run <= 0.05');
    verifyEqual(tc, height(Q), 1);
    verifyEqual(tc, Q.file, string(files{order}));
    verifyEqual(tc, Q.q_run, 0.03, 'AbsTol', 1e-12);
    A = readtable(fullfile(d, 'eloreta_alpha_wpli', files{order}));
    verifyEqual(tc, A.q_run, 0.03, 'AbsTol', 1e-12);
    E = readtable(fullfile(d, 'eloreta_alpha_wpli', files{3 - order}));
    verifyEqual(tc, height(E), 0);
    verifyTrue(tc, ismember('q_run', E.Properties.VariableNames));
end
end

%% Families counted before the tests (family_units, set_scales)
function test_family_units_correlation_sets(tc)
% a correlation set is one family however many numeric columns it
% matches (three PANSS scales: one); none for a set that matches no
% column, only text, only its own covariates, or only the ID and group
% columns. set_scales gives the matching columns in the table's order,
% without the covariates, ID and group (text kept: its callers drop it)
T = units_table();
S = units_settings({'Symptoms', '^PANSS_', {'age'}}, {});
verifyEqual(tc, set_scales(T, '^PANSS_', {'age'}, S), ["PANSS_P", "PANSS_N", "PANSS_G"]);
verifyEqual(tc, set_scales(T, '^PANSS_', {'age', 'PANSS_N'}, S), ["PANSS_P", "PANSS_G"]);
verifyEqual(tc, set_scales(T, '^notes$', {}, S), "notes");
verifyEmpty(tc, set_scales(T, '^(id|group)$', {}, S));
verifyEmpty(tc, set_scales(T, '^HAMD', {}, S));
verifyEqual(tc, family_units(S, T), 1 + 1);
none = {'No column', '^HAMD', {}; 'Text only', '^notes$', {}; 'Covariates only', '^(age|dose)$', {'age', 'dose'}; ...
    'ID and group', '^(id|group)$', {}};
for k = 1:size(none, 1)
    verifyEqual(tc, family_units(units_settings(none(k, :), {}), T), 1, none{k, 1});
end
verifyEqual(tc, family_units(units_settings([{'Symptoms', '^PANSS_', {'age'}}; none], {}), T), 1 + 1);
Tn = table([101; 102; 103], [1; 2; 1], [3; 4; 5], 'VariableNames', {'id', 'group', 'score'});   % numeric ID and group
verifyEqual(tc, set_scales(Tn, '.', {}, S), "score");
verifyEqual(tc, family_units(units_settings({'All', '.', {}}, {}), Tn), 1 + 1);
verifyEqual(tc, family_units(units_settings({'All', '.', {'score'}}, {}), Tn), 1);
S2 = units_settings({'Symptoms', '^PANSS_', {'age'}}, {});
S2.comparisons = struct('name', {'p - c', 'q - c', 'p - q'});
verifyEqual(tc, family_units(S2, T), 3 + 1);               % every comparison
verifyEqual(tc, family_units(S2, []), 3);                    % no subject table: the comparisons only
end

function test_family_units_covariate_sets(tc)
% a covariate set re-runs a correlation set with other covariates: one
% family more when it keeps a score. Without columns of its own it has
% the set's columns (also when the field is absent); with its own
% columns those replace the set's (also for a set that matches nothing);
% its own columns matching none, or only its covariates, or a set that
% does not exist: none
T = units_table();
sets = {'Symptoms', '^PANSS_', {'age'}; 'No column', '^HAMD', {}};
base = family_units(units_settings(sets, {}), T);
verifyEqual(tc, base, 1 + 1);
cs = {'Dose adjusted', 'Symptoms', {'age', 'dose'}, '', 1; ...
      'Positive scale only', 'Symptoms', {'age'}, '^PANSS_P$', 1; ...
      'Own columns matching none', 'Symptoms', {'age'}, '^YMRS', 0; ...
      'Its scores its covariates', 'Symptoms', {'PANSS_P', 'PANSS_N'}, '^PANSS_(P|N)$', 0; ...
      'Dose, in a set without columns', 'No column', {'age'}, '^dose$', 1; ...
      'No such set', 'Absent', {'age'}, '', 0};
for k = 1:size(cs, 1)
    verifyEqual(tc, family_units(units_settings(sets, cs(k, 1:4)), T), base + cs{k, 5}, cs{k, 1});
end
verifyEqual(tc, family_units(units_settings(sets, cs(:, 1:4)), T), base + sum([cs{:, 5}]));
S = units_settings(sets, {});
S.covariate_sets = struct('name', 'Without the field columns', 'correlations', 'Symptoms', 'covariates', {{'age', 'dose'}});
verifyEqual(tc, family_units(S, T), base + 1);
end

function test_family_units_joined_measures(tc)
% a measure the run joins to the subject table (the IAF of stage 1 with
% S.iaf_used, the spectral profile with S.spectral_profile) is a score
% only when the set names it exactly ('IAF' or '^IAF$'): counted before
% the table has it, but not for a broad pattern ('^IAF', '.'); once
% joined (T.Properties.UserData.joined) set_scales applies the same rule,
% while a column of the table's own with that name matches any pattern
T0 = table(["s1"; "s2"; "s3"], ["p"; "c"; "p"], [30; 40; 50], [10; 12; 14], 'VariableNames', {'id', 'group', 'age', 'score'});
units = @(pattern, iaf, spectral, T) family_units(setfield(setfield(units_settings( ...
    {'Alpha', pattern, {'age', 'score'}}, {}), 'iaf_used', iaf), 'spectral_profile', spectral), T);
verifyEqual(tc, units('IAF', true, false, T0), 2);
verifyEqual(tc, units('^IAF$', true, false, T0), 2);
verifyEqual(tc, units('^IAF_PAF$', true, false, T0), 2);
verifyEqual(tc, units('^IAF', true, false, T0), 1);         % broad: not before the join
verifyEqual(tc, units('.', true, false, T0), 1);            % age and score are its covariates
verifyEqual(tc, units('IAF', false, false, T0), 1);         % no IAF in this run
verifyEqual(tc, family_units(setfield(units_settings({'Alpha', 'IAF', {'age', 'IAF'}}, {}), 'iaf_used', true), T0), 1);   % IAF its covariate
verifyEqual(tc, units('^alpha_pw_post$', false, true, T0), 2);
verifyEqual(tc, units('^alpha', false, true, T0), 1);
T1 = T0;
T1.IAF = [9.5; 10; 10.5];  T1.IAF_PAF = [9.4; 10.1; 10.6];
T1.Properties.UserData = struct('joined', {{'IAF', 'IAF_PAF'}});
S = units_settings({'Alpha', 'IAF', {'age', 'score'}}, {});
verifyEqual(tc, set_scales(T1, 'IAF', {'age', 'score'}, S), "IAF");
verifyEqual(tc, set_scales(T1, '^IAF_PAF$', {'age', 'score'}, S), "IAF_PAF");
verifyEmpty(tc, set_scales(T1, '^IAF', {'age', 'score'}, S));
verifyEmpty(tc, set_scales(T1, '.', {'age', 'score'}, S));
verifyEqual(tc, units('IAF', false, false, T1), 2);         % in the table: named exactly
verifyEqual(tc, units('IAF', true, false, T1), 2);          % joined already: once
verifyEqual(tc, units('^IAF', true, false, T1), 1);
T2 = T1;
T2.Properties.UserData = [];                                % the table's own columns: any pattern
verifyEqual(tc, set_scales(T2, '^IAF', {'age', 'score'}, S), ["IAF", "IAF_PAF"]);
verifyEqual(tc, units('^IAF', false, false, T2), 2);
end

%% Spin permutations
function test_spin_permutations_properties(tc)
% every rotation is a permutation of the regions that keeps each region
% in its hemisphere (the networks keep their sizes); the right hemisphere
% is turned by the mirror image of the left's rotation, so on a cortex
% whose right sphere is the mirror of the left, homologous regions take
% homologous labels; the same seed gives the same rotations, another
% seed others; no sphere: none
nh = 12;
G = mirrored_sphere(nh, 4);
n = 2 * nh;  L = 1:2:n;  R = 2:2:n;                         % L1 R1 L2 R2 ...: R(j) is L(j)'s homologue
perm = spin_permutations(G, 50, RandStream('mrg32k3a', 'Seed', 7));
verifyEqual(tc, size(perm), [50, n]);
for r = 1:50
    verifyEqual(tc, sort(perm(r, :)), 1:n);
    verifyEqual(tc, G.hemi(perm(r, :)), G.hemi);
    verifyEqual(tc, perm(r, R), perm(r, L) + 1);
end
verifyGreaterThan(tc, nnz(perm ~= 1:n), 0.5 * numel(perm));   % mostly moved
verifyEqual(tc, spin_permutations(G, 50, RandStream('mrg32k3a', 'Seed', 7)), perm);
verifyNotEqual(tc, spin_permutations(G, 50, RandStream('mrg32k3a', 'Seed', 8)), perm);
G0 = G;  G0.sphere = [];
verifyEmpty(tc, spin_permutations(G0, 5, RandStream('mrg32k3a', 'Seed', 7)));
Gu = mirrored_sphere(nh, 4);                                % hemispheres of different sizes
Gu.sphere(end, :) = [];  Gu.hemi(end) = [];
pu = spin_permutations(Gu, 10, RandStream('mrg32k3a', 'Seed', 7));
for r = 1:10
    verifyEqual(tc, sort(pu(r, :)), 1:n - 1);
    verifyEqual(tc, Gu.hemi(pu(r, :)), Gu.hemi);
end
end

function test_spin_matching_has_least_distance(tc)
% each rotated hemisphere is matched one-to-one to the regions with the
% least total distance: with the rotations made as the help says (QR of
% a 3 x 3 Gaussian matrix from the same stream, signs fixed, a reflection
% turned into a rotation), the total chord distance of the matching
% equals the smallest over all 120 one-to-one matchings of 5 regions
nh = 5;  nrot = 20;
G = mirrored_sphere(nh, 9);
L = 1:2:2 * nh;
perm = spin_permutations(G, nrot, RandStream('mrg32k3a', 'Seed', 3));
rs = RandStream('mrg32k3a', 'Seed', 3);
P = G.sphere(L, :);
all_m = perms(1:nh);
for r = 1:nrot
    [Q, U] = qr(randn(rs, 3));
    Q = Q * diag(sign(diag(U)));
    if det(Q) < 0, Q(:, 1) = -Q(:, 1); end
    rot = P * Q';
    D = zeros(nh);
    for i = 1:nh
        for j = 1:nh
            D(i, j) = norm(P(i, :) - rot(j, :));             % region i's position, rotated region j
        end
    end
    [~, j_of] = ismember(perm(r, L), L);                    % region L(i) takes the label of L(j_of(i))
    cost = sum(D(sub2ind([nh nh], 1:nh, j_of)));
    best = min(arrayfun(@(m) sum(D(sub2ind([nh nh], 1:nh, all_m(m, :)))), 1:size(all_m, 1)));
    verifyEqual(tc, cost, best, 'AbsTol', 1e-12);
end
end

function test_spin_keeps_neighbours_together(tc)
% the regions that receive the labels of a set of neighbouring regions
% stay neighbours (a rotation keeps distances), unlike random labels:
% 34 regions per hemisphere, the 6 nearest to a point, mean chord distance
% between the regions that take their labels over 200 rotations
nh = 34;
G = mirrored_sphere(nh, 2);
L = 1:2:2 * nh;
P = G.sphere(L, :);
[~, o] = sort(sum((P - [0 0 1]) .^ 2, 2));
net = false(2 * nh, 1);  net(L(o(1:6))) = true;
perm = spin_permutations(G, 200, RandStream('mrg32k3a', 'Seed', 5));
rs = RandStream('mrg32k3a', 'Seed', 6);
spread = @(m) mean(pdist(G.sphere(m & G.hemi == 'L', :)));
d_spin = zeros(200, 1);  d_rand = d_spin;
for r = 1:200
    d_spin(r) = spread(net(perm(r, :)));
    q = 1:2 * nh;  q(L) = L(randperm(rs, nh));
    d_rand(r) = spread(net(q));
end
verifyLessThan(tc, mean(d_spin), mean(d_rand) - 0.3);
verifyLessThan(tc, mean(d_spin), 1.5 * spread(net));
end

%% Covariates (covariate_matrix, usable_covariates)
function test_covariate_matrix_coding(tc)
% numeric columns as they are (NaN kept), logical as 0/1; text as one
% indicator per level but the first (levels compared without case and
% spaces: 'F', ' f' and 'f' are one level), NaN in the rows without a
% level; numeric columns declared categorical as indicators named
% 'site=2'; a column not in the table: an error naming it, with a hint
% for a measure of the spectral profile
T = table("s" + (1:8)', [20; 25; NaN; 40; 35; 30; 28; 50], ["F"; "m"; " M "; "f"; ""; missing; "M"; " F"], ...
    ["right"; "left"; "ambi"; "right"; "left"; "right"; "right"; "left"], [1; 2; 3; 3; NaN; 1; 2; 1], ...
    logical([1; 0; 0; 1; 0; 0; 1; 0]), 'VariableNames', {'id', 'age', 'sex', 'hand', 'site', 'smoker'});
[Z, names] = covariate_matrix(T, {'age', 'sex', 'hand', 'site', 'smoker'}, {'site'});
verifyEqual(tc, names, {'age', 'sex=m', 'hand=left', 'hand=right', 'site=2', 'site=3', 'smoker'});
expected = [20 0 0 1 0 0 1; 25 1 1 0 1 0 0; NaN 1 0 0 0 1 0; 40 0 0 1 0 1 1; ...
            35 NaN 1 0 NaN NaN 0; 30 NaN 0 1 0 0 0; 28 1 0 1 1 0 1; 50 0 1 0 0 0 0];
verifyTrue(tc, isequaln(Z, expected), mat2str(Z));
[Z, names] = covariate_matrix(T, {'site'});                  % not declared: one column
verifyEqual(tc, names, {'site'});
verifyTrue(tc, isequaln(Z, T.site));
Tc = T;  Tc.sex = categorical(Tc.sex);                       % a categorical column like text
[Zc, names] = covariate_matrix(Tc, {'sex'});
verifyEqual(tc, names, {'sex=m'});
verifyTrue(tc, isequaln(Zc, expected(:, 2)));
[Z, names] = covariate_matrix(T, {});
verifyEqual(tc, size(Z), [8, 0]);
verifyEmpty(tc, names);
verifyError(tc, @() covariate_matrix(T, {'dose'}), 'covariate_matrix:column');
try
    covariate_matrix(T, {'alpha_pw_post'});
catch err
    verifySubstring(tc, err.message, 'alpha_pw_post is not in the subject table: it is a measure of the spectral profile');
end
end

function test_usable_covariates_constant_missing_collinear(tc)
% without groups (a correlation set): left out, in order, a constant
% covariate, one missing for all, one with a single value, and one equal
% to a + 2 b (collinear with those kept before it); the note names them by
% reason; the warning is given when the note is not asked for, and none
% when nothing is left out
rs = RandStream('mrg32k3a', 'Seed', 21);
n = 12;
age = 20 + 30 * rand(rs, n, 1);  a = randn(rs, n, 1);  b = randn(rs, n, 1);
one = nan(n, 1);  one(4) = 3;
Z = [age, 5 * ones(n, 1), nan(n, 1), one, a, b, a + 2 * b];
names = {'age', 'const', 'empty', 'one', 'a', 'b', 'ab'};
[Zk, kept, note] = usable_covariates(Z, names, 'Scores', []);
verifyEqual(tc, kept, {'age', 'a', 'b'});
verifyEqual(tc, Zk, [age, a, b]);
verifyEqual(tc, char(note), ['Scores: covariate(s) left out in these subjects: const, empty, one (missing or ' ...
    'constant); ab (collinear)']);
verifyWarning(tc, @() usable_covariates(Z, names, 'Scores', []), 'permu:covariates');
[Zk, kept, note] = verifyWarningFree(tc, @() usable_covariates([age, a], {'age', 'a'}, 'Scores', []));
verifyEqual(tc, kept, {'age', 'a'});
verifyEqual(tc, Zk, [age, a]);
verifyEqual(tc, note, '');
[Zk, kept] = usable_covariates(zeros(n, 0), {}, 'Scores', []);  % none: none
verifyEqual(tc, size(Zk), [n, 0]);
verifyEmpty(tc, kept);
end

function test_usable_covariates_groups_and_missing_rows(tc)
% with groups (a comparison): a covariate in fewer than 2 subjects of a
% group is left out; a single value in one group (dose 0 in every
% control) is kept when at least 2 subjects of the other group share it,
% left out when 1 does; a covariate equal to age + 2 x group is collinear
% with the intercept, the group and age, and the one listed second is
% left out. The rank is judged on the rows the tests use (complete in
% every covariate kept): a covariate that differs only in a row where
% another is missing is constant there, so collinear
rs = RandStream('mrg32k3a', 'Seed', 22);
group = [zeros(10, 1); ones(10, 1)];
age = 20 + 30 * rand(rs, 20, 1);
rare = nan(20, 1);  rare([1 2 3 11]) = [1; 2; 3; 4];         % one patient has it
[~, kept, note] = usable_covariates([age, rare], {'age', 'rare'}, 'P - C', group);
verifyEqual(tc, kept, {'age'});
verifySubstring(tc, note, 'rare (missing in a group)');
dose = [zeros(10, 1); 100 + 50 * rand(rs, 10, 1)];
dose(11) = 0;                                                % one unmedicated patient
[~, kept, note] = usable_covariates([age, dose], {'age', 'dose'}, 'P - C', group);
verifyEqual(tc, kept, {'age'});
verifySubstring(tc, note, 'dose (one value in a group, which the other group (almost) never has)');
dose(12) = 0;                                                % two: kept
[~, kept] = usable_covariates([age, dose], {'age', 'dose'}, 'P - C', group);
verifyEqual(tc, kept, {'age', 'dose'});
x = age + 2 * group;
[Zk, kept, note] = usable_covariates([age, x], {'age', 'x'}, 'P - C', group);
verifyEqual(tc, kept, {'age'});
verifyEqual(tc, Zk, age);
verifySubstring(tc, note, 'x (collinear)');
[~, kept, ~] = usable_covariates([x, age], {'x', 'age'}, 'P - C', group);
verifyEqual(tc, kept, {'x'});                                % the order decides which
[~, kept] = usable_covariates([age, x], {'age', 'x'}, 'Scores', []);   % without the group: not collinear
verifyEqual(tc, kept, {'age', 'x'});
agem = age;  agem(5) = NaN;
c = 5 * ones(20, 1);  c(5) = 7;                              % 7 only where age is missing
[Zk, kept, note] = usable_covariates([agem, c], {'age', 'c'}, 'Scores', []);
verifyEqual(tc, kept, {'age'});
verifyTrue(tc, isequaln(Zk, agem));                          % the rows themselves kept (NaN): the tests drop them
verifySubstring(tc, note, 'c (collinear)');
[~, kept] = usable_covariates(c, {'c'}, 'Scores', []);       % alone: not constant
verifyEqual(tc, kept, {'c'});
end

%% NBS: the size of a component
function test_nbsstats_extent_and_intensity(tc)
% NBS 1.2's NBSstats on statistics given by hand: 5 regions, threshold
% 3, 4 permutations (rows 2-5). Data: edges 1-2 (5) and 2-3 (4) form a
% component of extent 2 and intensity (5 - 3) + (4 - 3) = 3; edge 4-5
% (10) one of extent 1 and intensity 7. Largest component of each
% permutation: extent 1 2 0 1, intensity 3 1 0 8. p (share of
% permutations at least as large): 1/4 and 3/4 with 'Extent', 2/4 and
% 1/4 with 'Intensity', which reverses the order of the two. NBSstats
% reads the size as written ('Intensity'): the lower-case 'intensity'
% of the settings gives the extent there, so compute_NBS_analysis
% translates it
N = 5;  ind = find(triu(true(N), 1));
col = @(i, j) find(ind == sub2ind([N N], i, j));
X = zeros(5, numel(ind));
X(1, [col(1, 2), col(2, 3), col(4, 5)]) = [5, 4, 10];
X(2, col(1, 3)) = 6;
X(3, [col(1, 2), col(1, 3)]) = 3.5;
X(5, col(2, 5)) = 11;
STATS = struct('thresh', 3, 'alpha', 1, 'N', N, 'test_stat', X, 'size', 'Extent');
p = nbs_p(STATS);
verifyEqual(tc, [p.p123, p.p45], [0.25, 0.75], 'AbsTol', 1e-12);
STATS.size = 'Intensity';
p = nbs_p(STATS);
verifyEqual(tc, [p.p123, p.p45], [0.5, 0.25], 'AbsTol', 1e-12);
STATS.size = 'intensity';
p = nbs_p(STATS);
verifyEqual(tc, [p.p123, p.p45], [0.25, 0.75], 'AbsTol', 1e-12);
STATS.size = 'Intensity';  STATS.alpha = 0.3;                % only the components with p <= alpha
p = nbs_p(STATS);
verifyEqual(tc, p.n, 1);
verifyEqual(tc, p.p45, 0.25, 'AbsTol', 1e-12);
end

function test_nbs_intensity_setting(tc)
% S.nbs.size = 'intensity' (lower case, as in the settings) through
% compute_NBS_analysis: 30 regions, 8 + 8 recordings of noise with one
% edge (2-5) far stronger in the patients. The suprathreshold components
% are the same with either size; that edge alone is a component of one
% edge, which about a third of the permutations match in extent (any of
% the 435 edges above z 3.1), almost none in intensity (its z far above
% the threshold); p_both = 2 p; the settings saved with the result
S = tc.TestData.S;
S.nbs = struct('thresh', 3.1, 'perms', 200, 'size', 'extent');
S.enrichment = struct('n_perm', 10);
S.figures = false;  S.covariates = {};  S.categorical_covariates = {};
n = 30;  nr = 16;
rs = RandStream('mrg32k3a', 'Seed', 11);
conn = zeros(1, n, n, nr);
for r = 1:nr
    A = 0.1 * randn(rs, n);  A = triu(A, 1) + triu(A, 1).';
    if r > nr / 2, A(2, 5) = A(2, 5) + 1;  A(5, 2) = A(2, 5); end
    conn(1, :, :, r) = A;
end
D = struct('ids', "s" + compose("%02d", (1:nr)'), 'roi_labels', {cellstr("R" + (1:n))}, 'conn', conn, ...
    'measures', {{'wpli'}});
T = table(D.ids, [repmat("control", nr / 2, 1); repmat("patient", nr / 2, 1)], 'VariableNames', {'id', 'group'});
G0 = struct('hemi', '', 'sphere', [], 'vertices', [], 'faces', [], 'fit_mm', NaN);   % no atlas geometry
oe = fullfile(tc.TestData.out, 'nbs_extent');  oi = fullfile(tc.TestData.out, 'nbs_intensity');
Re = compute_NBS_analysis(S, D, 1, T, table(), G0, oe, 'full');
S.nbs.size = 'intensity';
Ri = compute_NBS_analysis(S, D, 1, T, table(), G0, oi, 'full');
same = {'comparison', 'contrast', 'component', 'n_edges', 'n_nodes', 'regions'};
verifyEqual(tc, Ri(:, same), Re(:, same));
k = find(Ri.regions == "R2; R5");
verifyNumElements(tc, k, 1);
verifyEqual(tc, Ri.contrast(k), "patient > control");
verifyEqual(tc, Ri.n_edges(k), 1);
verifyLessThan(tc, Ri.p(k), 0.02);
verifyGreaterThan(tc, Re.p(k), 0.1);
verifyGreaterThanOrEqual(tc, Ri.p, 1 / 201);                 % (1 + b) / (perms + 1)
verifyEqual(tc, Ri.p_both, min(1, 2 * Ri.p), 'AbsTol', 1e-12);
verifyEqual(tc, load(fullfile(oi, 'NBS_full.mat')).settings_nbs.size, 'intensity');
E = readtable(fullfile(oi, 'edges_patient_control_full.csv'), 'TextType', 'string');
verifyEqual(tc, height(E), n * (n - 1) / 2);
verifyEqual(tc, [E.region_a(1), E.region_b(1)], ["R5", "R2"]);   % sorted by |z|: the planted edge first
end

%% The window-mean static configuration, end to end
function test_window_mean_static_configuration_end_to_end(tc)
% S.dynamic = false with the window mean (S.static_matrices =
% {'window_mean'}, the default until 1.4.0) and the four feature families
% (the whole recording, the default, is run end to end by
% test_static_integration with both): stage 1 (run_all) and the statistics (run_statistics) on 4 + 4
% simulated recordings of 60 s (static_test_recordings), wPLI only, few
% permutations. Every family (static_GT_window_mean,
% static_networks_window_mean, static_regions_window_mean, static_power,
% one comparison) has its table with finite statistics; family_p is the
% smallest p_maxT_family of the family; p_bb follows families.csv
% (p_maxT_family x F / R in a selected family, NaN otherwise); the
% features, reliability and NBS files of the window mean, and none of the
% whole recording. Minutes: stage 1 computes every window. Outputs in a
% temporary folder, removed after the test
root = tc.TestData.root;
addpath(fullfile(root, 'simulation'));
S = static_test_settings();
S.parallel = false;
S.static_matrices = {'window_mean'};
S.static_families = {'global', 'networks', 'regions', 'power'};
S.conn = {'wpli'};  S.state_conn = 'wpli';
S.n_perm = 200;
S.nbs = struct('thresh', 3.1, 'perms', 200, 'size', 'extent');
S.enrichment = struct('n_perm', 200);
S = setup_toolboxes(S);
S.data = static_test_recordings(S);
S.results = tempname;
tc.addTeardown(@() rmdir_if(S.results));
S.file_pattern = {'sub-*/eeg/*_eeg.set', 'sub-*/eeg/*_eeg.edf', 'sub-*/eeg/*_eeg.vhdr'};
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(S.data, 'participants.tsv');
S.id_column = 'participant_id';
log1 = evalc('run_all(S);');
Q = readtable(fullfile(S.results, 'Connectivity', 'stage1_summary.csv'), 'TextType', 'string');
verifyEqual(tc, Q.status, repmat("ok", 8, 1), log1);
w = warning('off', 'run_statistics:window_mean');            % the phase measure's window mean: said once
cw = onCleanup(@() warning(w));
log2 = evalc('run_statistics(S);');
verifyFalse(tc, contains(log2, 'failed'), log2);
out = fullfile(analysis_dir(S), 'Statistical analysis');
verifyFalse(tc, isfile(fullfile(out, 'failures.csv')));
tag = 'eloreta_alpha_wpli';
fams = {'static_GT_window_mean', 3; 'static_networks_window_mean', 28; 'static_regions_window_mean', 68; ...
    'static_power', 8};
Fm = readtable(fullfile(out, 'families.csv'), 'TextType', 'string');
verifyEqual(tc, sort(Fm.family), sort(string(tag) + " | " + string(fams(:, 1)) + " | patient - control"));
verifyTrue(tc, all(Fm.F == 4));
Su = readtable(fullfile(out, 'summary.csv'), 'TextType', 'string');
verifyEqual(tc, sort(Su.family), sort(string(fams(:, 1))));
verifyEqual(tc, Su.status, repmat("ok", 4, 1));
for f = 1:size(fams, 1)
    file = fullfile(out, tag, [fams{f, 1} '_group_comparison.csv']);
    verifyTrue(tc, isfile(file), file);
    if ~isfile(file), continue; end
    G = readtable(file, 'TextType', 'string');
    verifyEqual(tc, height(G), fams{f, 2}, fams{f, 1});
    verifyEqual(tc, unique(G.Comparison), "patient - control");
    verifyEqual(tc, [unique(G.N_A), unique(G.N_B)], [4, 4]);
    for v = {'diff', 't', 'g', 'mean_A', 'mean_B', 'sd_A', 'sd_B'}
        verifyTrue(tc, all(isfinite(G.(v{1}))), [fams{f, 1} ': ' v{1}]);
    end
    for v = {'p_unc', 'p_maxT_family', 'family_p', 'q_fdr', 'family_q'}
        verifyTrue(tc, all(G.(v{1}) >= 1 / (S.n_perm + 1) - 1e-12 & G.(v{1}) <= 1), [fams{f, 1} ': ' v{1}]);
    end
    verifyEqual(tc, unique(G.family_p), min(G.p_maxT_family), 'AbsTol', 1e-12);
    r = Fm(Fm.family == string(tag) + " | " + fams{f, 1} + " | patient - control", :);
    verifyEqual(tc, r.n_tests, height(G));
    if r.family_selected
        verifyEqual(tc, G.p_bb, min(1, G.p_maxT_family * r.F / r.R), 'AbsTol', 1e-12);
    else
        verifyTrue(tc, all(isnan(G.p_bb)));
    end
    verifyEqual(tc, logical(G.significant), G.p_bb <= S.alpha);
end
F = readtable(fullfile(out, tag, 'features_window_mean.csv'), 'TextType', 'string');
verifyEqual(tc, height(F), 8 * (3 + 28 + 68 + 8));
verifyTrue(tc, all(isfinite(F.value)));
R = readtable(fullfile(out, tag, 'static_reliability_window_mean.csv'), 'TextType', 'string');
verifyTrue(tc, all(isfinite(R.r_sb(R.family == "edges"))));
verifyFalse(tc, isfile(fullfile(out, tag, 'features_full.csv')) || isfile(fullfile(out, tag, 'static_reliability.csv')));
nbs = fullfile(analysis_dir(S), 'NBS', tag);
for f = {'NBS_window_mean.csv', 'NBS_window_mean.mat', 'enrichment_window_mean.csv', 'edges_patient_control_window_mean.csv'}
    verifyTrue(tc, isfile(fullfile(nbs, f{1})), f{1});
end
E = readtable(fullfile(nbs, 'edges_patient_control_window_mean.csv'), 'TextType', 'string');
verifyEqual(tc, height(E), 68 * 67 / 2);
verifyTrue(tc, all(isfinite(E.z)) && all(isfinite(E.difference)));
verifyFalse(tc, isfile(fullfile(nbs, 'NBS_full.csv')));
end

%% Helpers
function verify_values(tc, actual, expected)
% equal within 1e-12, NaN exactly where expected is NaN
verifyEqual(tc, isnan(actual), isnan(expected));
ok = ~isnan(expected);
verifyEqual(tc, actual(ok), expected(ok), 'AbsTol', 1e-12);
end

function T = units_table()
% a subject table: ID, group, a covariate, three numeric scales of one
% instrument, a dose and a text column
T = table(["s1"; "s2"; "s3"; "s4"], ["p"; "c"; "p"; "c"], [30; 40; 50; 35], [1; 2; 3; 4], [4; 5; 6; 2], ...
    [7; 8; 9; 1], [0; 100; 200; 0], ["a"; "b"; "c"; "d"], ...
    'VariableNames', {'id', 'group', 'age', 'PANSS_P', 'PANSS_N', 'PANSS_G', 'dose', 'notes'});
end

function S = units_settings(sets, covsets)
% the fields family_units reads: one comparison; sets {name, columns,
% covariates} and covariate sets {name, correlations, covariates, columns}
% one per row
S = struct('comparisons', struct('name', 'p - c'), 'id_column', 'id', 'group_column', 'group', ...
    'iaf_used', false, 'spectral_profile', false);
S.correlations = struct('name', {}, 'columns', {}, 'covariates', {});
for k = 1:size(sets, 1)
    S.correlations(k) = struct('name', sets{k, 1}, 'columns', sets{k, 2}, 'covariates', sets(k, 3));
end
S.covariate_sets = struct('name', {}, 'correlations', {}, 'covariates', {}, 'columns', {});
for k = 1:size(covsets, 1)
    S.covariate_sets(k) = struct('name', covsets{k, 1}, 'correlations', covsets{k, 2}, ...
        'covariates', covsets(k, 3), 'columns', covsets{k, 4});
end
end

function G = mirrored_sphere(nh, seed)
% nh regions per hemisphere at near-even places on the unit sphere
% (Fibonacci lattice, a little jitter), the right hemisphere the mirror
% image of the left (x to -x), the hemispheres interleaved: L1 R1 L2 R2 ...
rs = RandStream('mrg32k3a', 'Seed', seed);
k = (0:nh - 1)' + 0.5;
phi = acos(1 - 2 * k / nh);  theta = pi * (1 + sqrt(5)) * k;
P = [cos(theta) .* sin(phi), sin(theta) .* sin(phi), cos(phi)] + 0.05 * randn(rs, nh, 3);
P = P ./ sqrt(sum(P .^ 2, 2));
n = 2 * nh;
sphere = zeros(n, 3);  hemi = repmat(' ', n, 1);
sphere(1:2:n, :) = P;  hemi(1:2:n) = 'L';
sphere(2:2:n, :) = P .* [-1 1 1];  hemi(2:2:n) = 'R';
G = struct('hemi', hemi, 'sphere', sphere);
end

function p = nbs_p(STATS) %#ok<INUSD> (used by evalc)
% NBSstats quietly; p of the component of regions 1-2-3 and of 4-5 (NaN
% when not returned), and the number of components
[~, n_cnt, con_mat, pval] = evalc('NBSstats(STATS)');
p = struct('n', n_cnt, 'p123', NaN, 'p45', NaN);
for m = 1:n_cnt
    nodes = find(any(full(con_mat{m} | con_mat{m}'), 1));
    if isequal(nodes, [1 2 3]), p.p123 = pval(m); end
    if isequal(nodes, [4 5]), p.p45 = pval(m); end
end
end

function rmdir_if(d)
if isfolder(d), rmdir(d, 's'); end
end

function test_fdr_of_values_with_nan(tc)
% fdr_bh: Benjamini-Hochberg q values, NaN kept
p = [0.01 0.04 0.03 0.005 NaN];
q = fdr_bh(p);
verifyEqual(tc, q, [0.02 0.04 0.04 0.02 NaN], 'AbsTol', 1e-12);
end

function test_resolution_of_the_permutations(tc)
% max-statistic family p: a family can be selected only when
% 1/(n_perm + 1) <= alpha / F, whatever its size; here 324 families, as
% a PSD analysis can have
s = resolution_note(10000, 0.05, 324);
verifySubstring(tc, s, 'at most 0 of the 10000 permutations');
verifySubstring(tc, s, 'n_perm = 64799 would allow 9');
verifySubstring(tc, resolution_note(50000, 0.05, 324), 'at most 6 of the 50000 permutations');
verifySubstring(tc, resolution_note(5000, 0.05, 324), 'no family can be selected. n_perm >= 6479 is needed');
s = resolution_note(10000, 0.05, 15, "at most");
verifySubstring(tc, s, '15 families (at most); a family is selected alone');
verifySubstring(tc, s, 'at most 32 of');
verifyFalse(tc, contains(s, 'would allow'));
verifySubstring(tc, resolution_note(10000, 0.05), 'whatever the size of a family');
[~, e] = resolution_note(5000, 0.05, 324);              % no family can be selected: the callers warn
verifyLessThan(tc, e, 0);
[~, e] = resolution_note(50000, 0.05, 324);
verifyEqual(tc, e, 6);
[~, e] = resolution_note(10000, 0.05);
verifyTrue(tc, isnan(e));
verifySubstring(tc, resolution_note(50000, 0.05, 324), 'p_bb is then at least F / (n_perm + 1) = 0.0065');
end

function test_planned_static_families(tc)
% the static families of a matrix and measure, the band power once
% (planned_static_families), counted before the tests
Sf = struct('static_families', {{'global', 'networks', 'power'}});
verifyEqual(tc, planned_static_families(Sf, 1, 1), {'global', 'networks', 'power'});
verifyEqual(tc, planned_static_families(Sf, 2, 1), {'global', 'networks'});
verifyEqual(tc, planned_static_families(Sf, 1, 2), {'global', 'networks'});
verifyEqual(tc, size(planned_static_families(struct('static_families', {{}}), 1, 1)), [1 0]);
end

function test_subject_ids_matched_ignoring_case_and_zeros(tc)
% IDs of the table matched to the recordings one to one ignoring case,
% then leading zeros (Excel drops them); not when two rows fit one recording
S = tc.TestData.S;
d = fullfile(tc.TestData.out, 'loose');
mkdir(fullfile(d, 'data'));
for name = ["CASE_001", "CTRL_002", "CTRL_010", "QRS_005", "ABC_003"]
    writelines("x", fullfile(d, 'data', name + "_eo_ready.set"));
end
S.data = fullfile(d, 'data');  S.file_pattern = {'*_eo_ready.set'};  S.id_regexp = '^(.+?)_eo_ready$';
S.id_column = 'ID';  S.group_column = 'group';  S.groups = {'control', 'patient'};
S.spectral_profile = false;  S.iaf_used = false;
T = table(["case_001"; "CTRL_2"; "CTRL_10"; "qrs_005"; "Qrs_005"; "ABC_003"; "ZZZ_9"], ...
    ["patient"; "control"; "control"; "patient"; "patient"; "control"; "control"], (20:26)', 'VariableNames', {'ID', 'group', 'age'});
S.subs_info = fullfile(d, 'subjects.csv');
writetable(T, S.subs_info);
[R, matched] = read_subject_table(S);
verifyEqual(tc, R.ID, ["CASE_001"; "CTRL_002"; "CTRL_010"; "qrs_005"; "Qrs_005"; "ABC_003"; "ZZZ_9"]);
verifyEqual(tc, matched.table_id, ["case_001"; "CTRL_2"; "CTRL_10"]);
verifyEqual(tc, matched.recording_id, ["CASE_001"; "CTRL_002"; "CTRL_010"]);
[ids, g] = get_subject_groups(S, ["CASE_001_eo_ready", "CTRL_002_eo_ready", "ABC_003_eo_ready"]);
verifyEqual(tc, ids, ["CASE_001"; "CTRL_002"; "ABC_003"]);
verifyEqual(tc, g, [2; 1; 1]);                                   % S.groups = {'control', 'patient'}
S.data = fullfile(d, 'absent');                                  % no recordings: exact only
[R, matched] = read_subject_table(S);
verifyEqual(tc, R.ID, T.ID);
verifyEqual(tc, height(matched), 0);
end

function test_subject_table_built_from_the_file_names(tc)
% S.subs_info = '': the table built from the recordings' names (S.id_fields
% columns, groups from the start of the IDs or from a token, one group
% 'all' with S.groups = {}); with a table, S.id_fields adds the columns it
% lacks; the table check and the groups (get_subject_groups) use it
S = tc.TestData.S;
d = fullfile(tc.TestData.out, 'no_table');
mkdir(fullfile(d, 'data'));
names = ["C01_T0", "C01_T1", "C02_T0", "C02_T1", "P01_T0", "P01_T1", "P02_T0", "P02_T1"];   % as get_subs sorts them
for name = names, writelines("x", fullfile(d, 'data', name + "_eo.set")); end
S.data = fullfile(d, 'data');  S.file_pattern = {'*_eo.set'};  S.id_regexp = '^(.+?)_eo$';
S.results = fullfile(d, 'results');
S.spectral_profile = false;  S.iaf_used = false;
S.correlations = S.correlations([]);  S.covariate_sets = S.covariate_sets([]);
S.covariates = {};
S.subs_info = '';  S.id_column = 'ID';
S.id_fields = '(?<subject>[PC]\d+)_T(?<session>\d)';
S.groups = {'C', 'P'};  S.group_column = 'group';
S.comparisons = struct('name', 'T1 - T0', 'A', {{'session', '==', 1}}, 'B', {{'session', '==', 0}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
S = check_settings(S);
T = read_subject_table(S);
verifyEqual(tc, T.ID, names');
verifyEqual(tc, T.subject, extractBefore(names', 4));
verifyEqual(tc, T.session, repmat([0; 1], 4, 1));               % all numbers: numeric
verifyEqual(tc, T.group, extractBefore(names', 2));             % the start of the IDs
[txt, r] = evalc('check_subject_table(S)');
verifySubstring(tc, txt, 'built from the recordings');
verifyEqual(tc, r.n_group, [4, 4]);
verifyEqual(tc, r.sizes.n, "4 pairs");
[~, g] = get_subject_groups(S, names + "_eo");
verifyEqual(tc, g, [1; 1; 1; 1; 2; 2; 2; 2]);
S2 = S;  S2.groups = {};                                         % one group of every recording
S2 = check_settings(S2);
[~, g] = get_subject_groups(S2, names + "_eo");
verifyEqual(tc, g, ones(8, 1));
S3 = S;                                                          % the group from a token
S3.id_fields = '(?<group>[PC])(?<subject>\d+)_T(?<session>\d)';
S3.groups = {'C', 'P'};
S3 = check_settings(S3);
[~, g] = get_subject_groups(S3, names + "_eo");
verifyEqual(tc, g, [1; 1; 1; 1; 2; 2; 2; 2]);
S4 = S;                                                          % with a table: only the columns it lacks
writetable(table(names', ["a"; "a"; "a"; "a"; "b"; "b"; "b"; "b"], 'VariableNames', {'ID', 'subject'}), ...
    fullfile(d, 'subjects.csv'));
S4.subs_info = fullfile(d, 'subjects.csv');
S4.group_column = '';
verifyWarning(tc, @() read_subject_table(S4), 'read_subject_table:id_fields');
w = warning('off', 'read_subject_table:id_fields');  cw = onCleanup(@() warning(w));
T4 = read_subject_table(S4);
verifyEqual(tc, T4.subject, ["a"; "a"; "a"; "a"; "b"; "b"; "b"; "b"]);   % the table's
verifyEqual(tc, T4.session, repmat([0; 1], 4, 1));
S5 = S;  S5.id_fields = '(?<ID>P\d+)';                           % a token named as the ID column
verifyError(tc, @() check_settings(S5), 'check_settings:id_fields');
S5.id_fields = 'P\d+';                                           % no named token
verifyError(tc, @() check_settings(S5), 'check_settings:id_fields');
end

function S = subject_rows_settings(tc, name)
% recordings sub-001..sub-004 at T0 and T1 (sub-004 at T0 only), one row per
% subject (S.table_id_field) and columns per time point (S.wide_by)
S = tc.TestData.S;
d = fullfile(tc.TestData.out, name);
mkdir(fullfile(d, 'data'));
for rec = ["sub-001_T0", "sub-001_T1", "sub-002_T0", "sub-002_T1", "sub-003_T0", "sub-003_T1", "sub-004_T0"]
    writelines("x", fullfile(d, 'data', rec + "_eo.set"));
end
S.data = fullfile(d, 'data');  S.file_pattern = {'*_eo.set'};  S.id_regexp = '^(.+?)_eo$';
S.results = fullfile(d, 'results');
S.spectral_profile = false;  S.iaf_used = false;
S.correlations = S.correlations([]);  S.covariate_sets = S.covariate_sets([]);
S.covariates = {'age'};
S.id_column = 'ID';  S.group_column = 'group';  S.groups = {'control', 'patient'};
S.id_fields = '(?<subject>sub-\d+)_(?<time>T\d)';
S.table_id_field = 'subject';  S.wide_by = 'time';
S.comparisons = struct('name', {'T1 - T0', 'patient - control at T0'}, ...
    'A', {{'time', '==', 'T1'}, {'group', '==', 'patient'; 'time', '==', 'T0'}}, ...
    'B', {{'time', '==', 'T0'}, {'group', '==', 'control'; 'time', '==', 'T0'}}, ...
    'pair_by', {'subject', ''}, 'change', {{}, {}}, 'covariates', {{'MADRS'}, {}});
S.subs_info = fullfile(d, 'subjects.csv');
end

function test_one_row_per_subject_and_columns_per_time(tc)
% S.table_id_field: each recording takes its subject's row (matched exactly,
% then ignoring case, then also leading zeros and separators at the end, one
% to one); S.wide_by: "MADRS T0"/"MADRS_T1" give MADRS, each recording's own
% value ("dose t0" ignoring case); the table equals the same table written
% one row per recording; check_subject_table prints it and returns the table
% used, which subject_table_used writes (with its fingerprint) and which is
% not written with both options off; the subject without a recording and the
% recording without a row are named
S = subject_rows_settings(tc, 'subject_rows');
W = table(["sub-001"; "SUB-002"; "sub-3_"; "sub-009"], ["patient"; "control"; "patient"; "control"], ...
    [34; 29; 41; 50], [28; NaN; 22; 10], [15; NaN; 20; 9], [10; 0; 5; 1], [5; 0; 5; 1], 'VariableNames', ...
    {'ID', 'group', 'age', 'MADRS T0', 'MADRS_T1', 'dose t0', 'dose T1'});
writetable(W, S.subs_info);
S = check_settings(S);
[R, matched] = read_subject_table(S);
ids = ["sub-001_T0"; "sub-001_T1"; "sub-002_T0"; "sub-002_T1"; "sub-003_T0"; "sub-003_T1"];
verifyEqual(tc, R.ID, ids);
verifyEqual(tc, R.subject, extractBefore(ids, 8));            % as in the file names
verifyEqual(tc, R.time, repmat(["T0"; "T1"], 3, 1));
verifyEqual(tc, R.MADRS, [28; 15; NaN; NaN; 22; 20]);
verifyEqual(tc, R.dose, [10; 5; 0; 0; 5; 5]);
verifyEqual(tc, R.age, [34; 34; 29; 29; 41; 41]);
verifyEqual(tc, R.("MADRS T0"), [28; 28; NaN; NaN; 22; 22]);  % the originals kept
verifyEqual(tc, matched.table_id, ["SUB-002"; "sub-3_"]);
verifyEqual(tc, matched.recording_id, ["sub-002"; "sub-003"]);
verifyEqual(tc, R.Properties.UserData.subject_rows.no_recording, "sub-009");
verifyEqual(tc, R.Properties.UserData.subject_rows.no_row, "sub-004_T0");
% the same table written one row per recording gives the same columns
L = R(:, {'ID', 'subject', 'group', 'age', 'MADRS T0', 'MADRS_T1', 'dose t0', 'dose T1', 'MADRS', 'dose', 'time'});
L.Properties.UserData = [];
S1 = S;  S1.table_id_field = '';  S1.wide_by = '';  S1.id_fields = '';
S1.subs_info = fullfile(fileparts(S.subs_info), 'long.csv');
writetable(L, S1.subs_info);
R1 = read_subject_table(S1);
cols = {'ID', 'subject', 'group', 'age', 'MADRS', 'dose', 'time'};
A = R1(:, cols);  B = R(:, cols);
A.Properties.UserData = [];  B.Properties.UserData = [];
verifyEqual(tc, A, B);
[txt, r] = evalc('check_subject_table(S)');
verifySubstring(tc, txt, 'one row per subject (S.table_id_field = ''subject''): 3 subjects with recordings, 6 recordings');
verifySubstring(tc, txt, 'SUB-002 -> sub-002');
verifySubstring(tc, txt, 'column MADRS from "MADRS T0", "MADRS_T1"');
verifySubstring(tc, txt, 'dose t0 matched ignoring case');
verifyEqual(tc, r.no_row, "sub-004_T0");
verifyEqual(tc, r.no_recording, "sub-009");
verifyEqual(tc, r.sizes.n', ["2 pairs", "2 + 1"]);                % sub-002 has no MADRS (the paired covariate)
verifyEqual(tc, r.table_used.ID, ids);                       % the table used, returned, not written
verifyEqual(tc, r.table_used.MADRS, R.MADRS);
verifyEqual(tc, r.table_used.Properties.VariableNames, R.Properties.VariableNames);
verifyFalse(tc, isfile(fullfile(S.results, 'subject_table_used.csv')));
% subject_table_used: the copy that the statistics and the PSD analysis write
% to their folders, and its fingerprint (the table's text and both settings)
d = fullfile(fileparts(S.subs_info), 'copy');
[txt, fp, U] = evalc('subject_table_used(S, d)');
verifyMatches(tc, fp, '^[0-9a-f]{16}$');
verifyEqual(tc, fp, r.table_fingerprint);
verifySubstring(tc, txt, fp);
f = fullfile(d, 'subject_table_used.csv');
verifyEqual(tc, fp, hash_text(sprintf('%s\ntable_id_field=subject\nwide_by=time', fileread(f))));
C = readtable(f, 'VariableNamingRule', 'preserve', 'TextType', 'string', 'Delimiter', ',');
verifyEqual(tc, C.Properties.VariableNames, U.Properties.VariableNames);
verifyEqual(tc, C.ID, ids);
verifyEqual(tc, C.MADRS, R.MADRS);
verifyEqual(tc, C.dose, R.dose);
[fp0, U0] = subject_table_used(S1, fullfile(d, 'off'));       % both options off: nothing written
verifyEqual(tc, fp0, '');
verifyEmpty(tc, U0);
verifyFalse(tc, isfolder(fullfile(d, 'off')));
% with one row per recording and S.wide_by alone, and a third loose pass
% (separators at the end) in the default matching
S2 = S;  S2.table_id_field = '';
L2 = removevars(L, {'MADRS', 'dose', 'subject', 'time'});
L2.ID(2) = "sub-001_T1_";
S2.subs_info = fullfile(fileparts(S.subs_info), 'long2.csv');
writetable(L2, S2.subs_info);
S2 = check_settings(S2);
[R2, m2] = read_subject_table(S2);
verifyEqual(tc, m2.table_id, "sub-001_T1_");
verifyEqual(tc, R2.ID(2), "sub-001_T1");
verifyEqual(tc, R2.MADRS, R.MADRS);
verifyEqual(tc, R2.subject, R.subject);                        % from S.id_fields
end

function test_subject_rows_that_stop_the_run(tc)
% a subject matching two rows, two subjects matching one row, a column X
% next to "X T0", one X and time given by two columns, a table column
% named as S.table_id_field: errors; check_settings refuses tokens that S.id_fields
% lacks, the options without a table and one token for both
S = subject_rows_settings(tc, 'subject_rows_stop');
S = check_settings(S);
base = table(["sub-001"; "sub-002"; "sub-003"], ["patient"; "control"; "patient"], [34; 29; 41], [1; 2; 3], ...
    [4; 5; 6], 'VariableNames', {'ID', 'group', 'age', 'MADRS T0', 'MADRS T1'});
W = base;  W.ID(2) = "SUB-002";  W.ID(3) = "Sub-002";         % two rows for sub-002 (case)
writetable(W, S.subs_info);
verifyError(tc, @() read_subject_table(S), 'read_subject_table:two_rows');
W = base;  W.ID(1) = "sub-2";                                  % sub-002 by its leading zeros, one to one
writetable(W([1 3], :), S.subs_info);
R = read_subject_table(S);
verifyEqual(tc, R.ID, ["sub-002_T0"; "sub-002_T1"; "sub-003_T0"; "sub-003_T1"]);
verifyEqual(tc, R.subject, ["sub-002"; "sub-002"; "sub-003"; "sub-003"]);
W = base;  W.MADRS = [1; 1; 1];
writetable(W, S.subs_info);
verifyError(tc, @() read_subject_table(S), 'read_subject_table:wide_by');
W = base;  W.("MADRS_T0") = [1; 2; 3];
writetable(W, S.subs_info);
verifyError(tc, @() read_subject_table(S), 'read_subject_table:wide_by');
W = base;  W.subject = ["a"; "b"; "c"];
writetable(W, S.subs_info);
verifyError(tc, @() read_subject_table(S), 'read_subject_table:subject_rows');
S2 = S;  S2.table_id_field = 'session';
verifyError(tc, @() check_settings(S2), 'check_settings:subject_rows');
S2 = S;  S2.subs_info = '';
verifyError(tc, @() check_settings(S2), 'check_settings:subject_rows');
S2 = S;  S2.wide_by = 'subject';
verifyError(tc, @() check_settings(S2), 'check_settings:subject_rows');
end

function test_example_settings_of_each_design(tc)
% the examples of examples/ with two recordings per subject, on the
% recordings and tables their help describes (twelve patients at T0 and
% T1, one at T0 only; two arms of six in settings_group_by_change.m):
% every recording finds its row, the comparison and the correlations have
% the sample sizes of their design (pairs, changes per arm, the recordings
% of each time point), the groups are the time points (the arms), the
% table with one row per subject gives the table with one row per
% recording, and without a table the groups are the time points of the
% file names
root = tc.TestData.root;
addpath(fullfile(root, 'examples'));
cp = onCleanup(@() rmpath(fullfile(root, 'examples')));
d = fullfile(tc.TestData.out, 'examples_of_each_design', 'cleaned');
mkdir(d);
subjects = "sub-" + compose("%03d", (1:12)');
arm = repmat(["active"; "sham"], 6, 1);
age = (31:42)';
m0 = [28; 22; 30; 25; 19; 27; 31; 24; 26; 29; 21; 23];
m1 = [15; 20; 18; 21; 12; 16; 27; 22; 25; 26; 20; NaN];
for k = 1:12
    writelines("x", fullfile(d, subjects(k) + "_T0_eeg.set"));
    if k < 12, writelines("x", fullfile(d, subjects(k) + "_T1_eeg.set")); end
end
long = table([subjects + "_T0"; subjects + "_T1"], [subjects; subjects], [repmat("T0", 12, 1); repmat("T1", 12, 1)], ...
    [age; age], [m0; m1], 'VariableNames', {'ID', 'subject', 'time', 'age', 'MADRS'});
writetable(long, fullfile(d, 'long.csv'));
wide = table(subjects, age, m0, m1, 'VariableNames', {'ID', 'age', 'MADRS T0', 'MADRS T1'});
writetable(wide, fullfile(d, 'wide.csv'));
arms = table(subjects, arm, age, m0, m1, 'VariableNames', {'ID', 'arm', 'age', 'MADRS T0', 'MADRS T1'});
writetable(arms, fullfile(d, 'arms.csv'));
w = warning('off', 'all');  cw = onCleanup(@() warning(w));        % the pairs of the made-up recordings are few
designs = {'settings_one_row_per_recording_paired', 'long.csv', ["11 pairs"; "12"; "11"], [12, 11]; ...
           'settings_one_row_per_subject_paired', 'wide.csv', ["11 pairs"; "12"; "11"], [12, 11]; ...
           'settings_group_by_change', 'arms.csv', ["6 + 5"; "12"], [11, 12]};
for c = 1:size(designs, 1)
    S = check_settings(feval(designs{c, 1}, d, fullfile(d, designs{c, 2})));
    verifyEqual(tc, S.results, fullfile(fileparts(d), 'results'), designs{c, 1});
    [txt, r] = evalc('check_subject_table(S)');
    verifySubstring(tc, txt, '23 recordings, 23 with a row', designs{c, 1});
    verifyEqual(tc, r.n_group, designs{c, 4}, designs{c, 1});
    verifyEqual(tc, r.sizes.n, designs{c, 3}, designs{c, 1});
    verifyTrue(tc, all(r.sizes.testable), designs{c, 1});
    if c >= 2
        verifySubstring(tc, txt, 'one row per subject (S.table_id_field = ''subject''): 12 subjects with recordings, 23 recordings');
    end
    if c == 2, T = r.table_used; end
end
L = long(ismember(long.ID, T.ID), :);
[~, i] = sort(L.ID);  L = L(i, :);  [~, j] = sort(T.ID);  T = T(j, :);
for col = ["ID", "subject", "time", "age", "MADRS"]                    % the table of one row per recording
    verifyEqual(tc, T.(col), L.(col), col);
end
d2 = fullfile(tc.TestData.out, 'examples_of_each_design', 'no_table', 'cleaned');
mkdir(d2);
for n = reshape("sub-" + compose("%03d", (1:6)') + ["_T0", "_T1"] + "_eeg.set", 1, [])
    writelines("x", fullfile(d2, n));
end
S = check_settings(settings_no_subject_table(d2));
[txt, r] = evalc('check_subject_table(S)');
verifySubstring(tc, txt, 'built from the recordings');
verifyEqual(tc, r.n_group, [6, 6]);
verifyEqual(tc, r.sizes.n, "6 pairs");
end
