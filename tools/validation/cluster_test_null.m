function T = cluster_test_null(n_sim, S)
%CLUSTER_TEST_NULL Family-wise error of the channel cluster test and of the max-T over channels under the null.
%   T = cluster_test_null()          the documented size
%   T = cluster_test_null(n_sim)     fewer datasets, for a quick check
%   T = cluster_test_null(n_sim, S)  with settings S (pipeline_settings), e.g.
%                                S.toolbox_paths when the toolboxes are not
%                                in the Toolboxes folder next to the repository
%
%   Reproduces the table "Sign flips and permutations under the null"
%   of docs/validation.md (section "Statistics of stage 4 and of the PSD
%   analysis"), with the current perm_ancova_maxT, cluster_perm_test and
%   psd_adjacency of this repository.
%   Data: 54 channels of the default cap (S.montages{1}, 'ASA_10-05_343'),
%   spatially correlated (Gaussian in the distance between the
%   electrodes, scale half the median distance), FieldTrip's
%   triangulation neighbours (psd_adjacency, ft_prepare_neighbours); no
%   difference between the groups; Welch t (Welch-type G with age as
%   covariate) with 1000 draws (perm_ancova_maxT); clusters at the
%   two-sided 0.05 threshold (cluster_perm_test), and the max-T over the
%   54 channels (p_maxT: a family of 54 correlated tests). Cases:
%   25 + 25; 10 + 30 with the group of 10 three times as variable, without
%   and with age (uniform over 20-60 years, no effect) as covariate; with
%   skewed noise (standardised chi-square with 4 degrees of freedom,
%   skewness 1.41, before the spatial mixing): 25 + 25, and 10 + 30 with
%   the group of 10 as variable as the other, 1.5 and 3 times as variable.
%   Each case with sign flips
%   (S.group_test 'sign_flip') and with permutations ('permutation'), on
%   the same datasets.
%   Needs FieldTrip (and the toolboxes setup_toolboxes requires for S).
%   Default (that of the documented table): n_sim = 4000 datasets per case.
%   Seeds: the data of case c from RandStream('mrg32k3a', 'Seed', 23 + c),
%   in the order of the datasets; perm_ancova_maxT's seed is the dataset's
%   number.
%   T and the printout: per case and null, the share of datasets with a
%   cluster p (or a p_maxT) at or below 0.05, 0.01 and 0.005 (family-wise
%   error at those levels), with the 95% Clopper-Pearson interval at 0.05.
%   Uses an open parallel pool (parfor over the datasets); without one it
%   runs serially. Run time with the defaults: about 6 minutes with 6
%   workers.
%   The cluster masses are sums of z (each draw's Welch t as z on its own
%   degrees of freedom).
if nargin < 1 || isempty(n_sim), n_sim = 4000; end
[~, n_workers] = validation_setup();
if nargin < 2 || isempty(S), S = pipeline_settings(); end
S.parallel = false;
S = setup_toolboxes(S);
el = get_ftElec(S.montages{1});
chans = {'Fp1','Fp2','F7','F3','Fz','F4','F8','FC5','FC1','FC2','FC6','T7','C3','Cz','C4','T8','CP5','CP1', ...
       'CP2','CP6','P7','P3','Pz','P4','P8','O1','Oz','O2','AF3','AF4','FC3','FC4','C1','C2','CP3','CP4', ...
       'P1','P2','PO3','PO4','F1','F2','FT7','FT8','TP7','TP8','PO7','PO8','F5','F6','C5','C6','P5','P6'};
chans = chans(ismember(lower(chans), lower(el.label)));
A = psd_adjacency('sensor', chans, S);
[~, row] = ismember(lower(chans), lower(el.label));
pos = el.chanpos(row, :);
K = numel(chans);
Dm = squareform(pdist(pos));
Cs = exp(-(Dm / (0.5 * median(Dm(:)))) .^ 2);           % spatial correlation
Lc = chol(Cs + 1e-6 * eye(K), 'lower');
fprintf('Cluster test and max-T under the null, %d channels, %d datasets per case\n', K, n_sim);
%        nA nB sdA  skewed age
cases = [25 25 1    0      0
         10 30 3    0      0
         10 30 3    0      1
         25 25 1    1      0
         10 30 1    1      0
         10 30 1.5  1      0
         10 30 3    1      0];
lv = [0.05 0.01 0.005];
T = table();
for c = 1:size(cases, 1)
    nA = cases(c, 1);  nB = cases(c, 2);  sdA = cases(c, 3);  skewed = cases(c, 4) == 1;  with_age = cases(c, 5) == 1;
    rs = RandStream('mrg32k3a', 'Seed', 23 + c);
    g = [false(nA, 1); true(nB, 1)];
    Ys = cell(n_sim, 1);  Zs = cell(n_sim, 1);
    for i = 1:n_sim
        if skewed
            E = (sum(randn(rs, nA + nB, K, 4) .^ 2, 3) - 4) / sqrt(8);
        else
            E = randn(rs, nA + nB, K);
        end
        Y = E * Lc';
        Y(~g, :) = sdA * Y(~g, :);
        Ys{i} = Y;
        if with_age, Zs{i} = 20 + 40 * rand(rs, nA + nB, 1); end
    end
    for nu = {'sign_flip', 'permutation'}
        null = nu{1};
        pc = ones(n_sim, 1);  pm = ones(n_sim, 1);
        parfor (i = 1:n_sim, n_workers)
            [R, D] = perm_ancova_maxT(Ys{i}, g, Zs{i}, struct('n_perm', 1000, 'seed', i, 'n_boot', 0, 'null', null));
            C = cluster_perm_test(D.t_obs, D.T, D.df, A, 0.05);
            if ~isempty(C.cluster_p), pc(i) = min(C.cluster_p); end
            pm(i) = min(R.p_maxT);
        end
        fc = arrayfun(@(a) mean(pc <= a), lv);  fm = arrayfun(@(a) mean(pm <= a), lv);
        [~, cc] = binofit(sum(pc <= 0.05), n_sim);  [~, cm] = binofit(sum(pm <= 0.05), n_sim);
        T = [T; table(nA, nB, sdA, skewed, with_age, string(null), fc(1), cc(1), cc(2), fc(2), fc(3), ...
            fm(1), cm(1), cm(2), fm(2), fm(3), 'VariableNames', {'nA', 'nB', 'sd_ratio', 'skewed', 'covariate', ...
            'null', 'cluster_05', 'cluster_05_low', 'cluster_05_high', 'cluster_01', 'cluster_005', ...
            'maxT_05', 'maxT_05_low', 'maxT_05_high', 'maxT_01', 'maxT_005'})]; %#ok<AGROW>
        fprintf(['%d + %d, SD of the %d x%g, %s noise%s, %s: clusters %.3f (95%% CI %.3f-%.3f), at 0.01 %.4f, ' ...
            'at 0.005 %.4f; max-T %.3f (%.3f-%.3f), at 0.01 %.4f, at 0.005 %.4f\n'], nA, nB, nA, sdA, ...
            char(string(ifelse(skewed, 'skewed', 'normal'))), char(string(ifelse(with_age, ', age', ''))), null, ...
            fc(1), cc(1), cc(2), fc(2), fc(3), fm(1), cm(1), cm(2), fm(2), fm(3));
    end
end
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end
