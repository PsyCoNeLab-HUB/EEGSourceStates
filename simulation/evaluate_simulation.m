function rep = evaluate_simulation(S, truth)
%EVALUATE_SIMULATION Score the results of a simulated dataset against what was planted.
%   rep = evaluate_simulation(S, truth) with S the settings of the run and
%   truth the struct (or the file) written by sim.simulate_dataset:
%   - pairing of planted and recovered states: the one-to-one pairing that
%     gives the most windows their planted state (match). The pairing with
%     the best summed map correlation (match_by_maps) is reported but not
%     used: the maps resemble the planted network masks only weakly (r ~
%     0.2, leakage), so that pairing can be wrong and score well-recovered
%     labels at chance (one seed in ten of the validation grid);
%   - r_match: correlation of each planted network pattern (centred edge
%     mask) with the paired recovered map (centred);
%   - accuracy: share of windows labelled with the planted state at the
%     window centre (raw and smoothed labels); chance: expected from the
%     label frequencies alone; ari_raw, ari_smoothed: adjusted Rand index of
%     recovered and true labels (no pairing needed);
%   - occupancy_r: correlation across subjects of recovered Coverage and
%     true time in each state;
%   - the same at the planted number of states (planted_k), from the
%     clustering's own solution;
%   - stage 4: Coverage of the state matched to planted state 2 (second
%     group - first) and its correlation with PSYRATS_AudHall_Scale in the
%     second group; the share of correlations that are null by
%     construction with p < alpha (false positives);
%   - the surrogate test of the states (results.null_test), when run.
if ischar(truth) || isstring(truth)
    T = load(truth, 'truth');
    truth = T.truth;
end
tag = sprintf('%s_%s_%s', S.inv{1}, S.bands(1).name, S.conn{S.co});
R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results');
res = R.results;
K0 = numel(truth.state_networks);
nroi = numel(truth.roi_labels);
[~, roi_loc] = ismember(res.roi_labels, truth.roi_labels);
low = find(tril(true(nroi), -1));
Pl = zeros(K0, numel(low));
for k = 1:K0
    m = truth.state_masks(roi_loc, k);
    M = double(m & m');
    v = M(low)' - mean(M(low));
    Pl(k, :) = v / norm(v);
end

% labels and true labels, subject by subject in the order of the clustering
ids = string(res.ids);
[~, tloc] = ismember(ids, string({truth.subjects.id}));
L_true = cell(numel(ids), 1);  L_raw = L_true;  L_smo = L_true;  cover = zeros(numel(ids), size(res.kept_maps, 3));
stop = cumsum(res.sub_trials);  start = stop - res.sub_trials + 1;
for s = 1:numel(ids)
    C = load(fullfile(S.results, 'Connectivity', 'cmats', res.subjects{s}, ...
        sprintf('cmats_%s_%s_%s_%s.mat', S.inv{1}, file_tag(S.montages{1}), file_tag(S.atlases{1}), S.bands(1).name)), 'info');
    t = C.info.windows{S.co}.centre_s;
    lab = truth.subjects(tloc(s)).labels_100Hz;
    L_true{s} = reshape(double(lab(min(numel(lab), floor(t(:) * truth.labels_rate_hz) + 1))), [], 1);
    L_raw{s} = reshape(double(res.labels(start(s):stop(s))), [], 1);
end
for g = 1:numel(S.group_files)
    f = fullfile(bns_run_dir(S), 'Results - smoothing', sprintf('backfitting_%s_%s.mat', S.group_files{g}, tag));
    if ~isfile(f), continue; end
    B = load(f);
    lab = B.(['poulsen_temporal_smoothedLabels_' S.group_files{g}]);
    [~, w] = ismember(string(B.ids), ids);
    for i = 1:numel(w)
        L_smo{w(i)} = double(lab{i}(:));
        cover(w(i), :) = accumarray(L_smo{w(i)}, 1, [size(cover, 2), 1])' / numel(L_smo{w(i)});
    end
end
Lt = vertcat(L_true{:});  Lr = vertcat(L_raw{:});  Ls = vertcat(L_smo{:});

maps = reshape(res.kept_maps, nroi * nroi, []);
maps = maps(low, :)';
maps = maps - mean(maps, 2);
maps = maps ./ vecnorm(maps, 2, 2);
Rm = Pl * maps';                                     % planted x recovered
Kr = size(maps, 1);
match = best_match(accumarray([Lt, Lr], 1, [K0, Kr]));   % by labels: most windows right
rep.match_by_maps = best_match(Rm);
to_planted = zeros(1, size(maps, 1));
to_planted(match(match > 0)) = find(match > 0);
rep.K_chosen = size(maps, 1);
rep.K_planted = K0;
rep.r_match = arrayfun(@(k) Rm(k, max(match(k), 1)) * (match(k) > 0), 1:K0);
rep.accuracy_raw = mean(reshape(to_planted(Lr), [], 1) == Lt);
rep.accuracy_smoothed = mean(reshape(to_planted(Ls), [], 1) == Lt);
rep.chance_raw = sum(arrayfun(@(k) mean(Lt == k) * mean(to_planted(Lr) == k), 1:K0));
rep.chance_smoothed = sum(arrayfun(@(k) mean(Lt == k) * mean(to_planted(Ls) == k), 1:K0));
occ_true = vertcat(truth.subjects(tloc).occupancy_sampled);
rep.occupancy_r = nan(1, K0);
for k = find(match > 0)
    rep.occupancy_r(k) = corr(cover(:, match(k)), occ_true(:, k));
end
rep.match = match;
rep.ari_raw = adjusted_rand(Lr, Lt);
rep.ari_smoothed = adjusted_rand(Ls, Lt);
rep.anticorrelated_windows = res.anticorrelated_windows;
rep.clustering = 'modkmeans';
if isfield(res, 'clustering'), rep.clustering = res.clustering; end
rep.null_test = table();
if isfield(res, 'null_test'), rep.null_test = res.null_test; end

% at the planted k, from the clustering's own solution (raw labels)
iK = find(cellfun(@(A) size(A, 2), res.Res.A_all) == K0, 1);
if ~isempty(iK)
    A = res.Res.A_all{iK}';  A = A - mean(A, 2);  A = A ./ vecnorm(A, 2, 2);
    Rk = Pl * A';
    Lk = reshape(double(res.Res.L_all{iK}), [], 1);
    mk = best_match(accumarray([Lt, Lk], 1, [K0, size(A, 1)]));
    tp = zeros(1, size(A, 1));  tp(mk(mk > 0)) = find(mk > 0);
    rep.planted_k.r_match = arrayfun(@(k) Rk(k, max(mk(k), 1)) * (mk(k) > 0), 1:K0);
    rep.planted_k.accuracy_raw = mean(reshape(tp(Lk), [], 1) == Lt);
    rep.planted_k.chance_raw = sum(arrayfun(@(k) mean(Lt == k) * mean(tp(Lk) == k), 1:K0));
    cov_k = zeros(numel(ids), K0);
    for s = 1:numel(ids)
        l = Lk(start(s):stop(s));
        for k = 1:K0, cov_k(s, k) = mean(l == mk(k)); end
    end
    rep.planted_k.occupancy_r = arrayfun(@(k) corr(cov_k(:, k), occ_true(:, k)), 1:K0);
    rep.planted_k.ari_raw = adjusted_rand(Lk, Lt);
end

% stage 4
st = fullfile(analysis_dir(S), 'Statistical analysis', tag);
m2 = match(min(2, K0));
rep.group_effect = table();  rep.n_group_tests = 0;  rep.n_group_significant_fdr = 0;
f = fullfile(st, 'microfeatures_smoothed_group_comparison.csv');
if ~isfile(f), f = fullfile(st, 'microfeatures_raw_group_comparison.csv'); end   % raw labels only (dwPLI states)
if isfile(f)
    G = readtable(f, 'FileType', 'text', 'Delimiter', ',', 'TextType', 'string');   % commas, not guessed
    rep.group_effect = G(G.Parameter == "Coverage" & G.state == m2, :);
    rep.n_group_tests = height(G);
    rep.n_group_significant_fdr = nnz(G.q_fdr < S.alpha);
    if ismember('significant', G.Properties.VariableNames)       % after the adjustment over families
        rep.n_group_significant_bb = nnz(G.significant);
    end
end
rep.planted_corr = table();  rep.n_null_corr = 0;  rep.null_corr_significant = 0;  rep.null_corr_p_below_alpha = NaN;
f = fullfile(st, 'microfeatures_smoothed_correlations.csv');
if ~isfile(f), f = fullfile(st, 'microfeatures_raw_correlations.csv'); end
if isfile(f)                                % none with too few subjects per group
    Cr = readtable(f, 'FileType', 'text', 'Delimiter', ',', 'TextType', 'string');
    rep.planted_corr = Cr(Cr.Scale == "PSYRATS_AudHall_Scale" & Cr.Parameter == "Coverage" & Cr.state == m2, :);
    null = Cr.Scale ~= "PSYRATS_AudHall_Scale";
    rep.n_null_corr = nnz(null);
    rep.null_corr_significant = nnz(null & Cr.q_fdr < S.alpha);
    if ismember('significant', Cr.Properties.VariableNames)
        rep.null_corr_significant_bb = nnz(null & Cr.significant);
    end
    rep.null_corr_p_below_alpha = mean(Cr.p_unc(null) < S.alpha);
end
end

function a = adjusted_rand(x, y)
% adjusted Rand index of two labelings of the same windows
[~, ~, x] = unique(x(:));  [~, ~, y] = unique(y(:));
C = accumarray([x, y], 1);
pairs = @(v) sum(v .* (v - 1) / 2);
e = pairs(sum(C, 2)) * pairs(sum(C, 1)') / pairs(sum(C(:)));
m = (pairs(sum(C, 2)) + pairs(sum(C, 1)')) / 2;
a = (pairs(C(:)) - e) / (m - e);
end

function match = best_match(R)
% planted state k -> recovered state, maximising the summed score R (planted x
% recovered: windows in common, or map correlations)
[K0, Kr] = size(R);
match = zeros(1, K0);
best = -inf;
if Kr >= K0
    for c = nchoosek(1:Kr, K0)'
        for q = perms(c')'
            s = sum(R(sub2ind(size(R), 1:K0, q')));
            if s > best, best = s; match = q'; end
        end
    end
else
    for c = nchoosek(1:K0, Kr)'
        for q = perms(1:Kr)'
            s = sum(R(sub2ind(size(R), c', q')));
            if s > best, best = s; match = zeros(1, K0); match(c) = q'; end
        end
    end
end
end
