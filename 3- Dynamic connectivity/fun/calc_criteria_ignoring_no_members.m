%% Function to compute different criteria for optimal cluster selection
% X: input data of clustering (in case of EEG: channels x samples)
% A_All: microstates or clusters maps for the cluster range.
% L_All: cluster affiliation for the cluster range
% K_range: numbers of clusters of A_all / L_all
% opts (optional): polarity ('ignore', the modkmeans rule, default; or
%   'signed'), max_pairwise (largest cluster for which calc_fitmeas, which
%   builds cluster x cluster matrices, is called; larger data use the same
%   formulas without those matrices; default 10000 windows), k_selection
%   ('median_vote', default, or 'meta_criterion'; both are computed and
%   reported)
%
% Fit measures of the Microstate EEGlab toolbox (calc_fitmeas: KL_nrm, CV)
% and 8 cluster validity indices of the CVIK toolbox (ch, db2, pbm, sdbw,
% sf, sv, xb, wb), computed after removing the clusters without members;
% each criterion ranks the cluster solutions, and the meta-criterion
% IQM^2 / IQR of the ranks (Custo et al. 2017, Bréchet et al. 2019) picks the
% number of clusters, or the median vote does (below). Details:
% - the windows are given the polarity under which modkmeans assigned them
%   (it ignores the sign: a window anti-correlated with a map belongs to
%   it); Euclidean indices on unaligned windows would score a partition
%   the clustering never made;
% - the choice of K. The meta-criterion IQM^2 / IQR of the ranks is
%   unstable with these criteria: KL_nrm is undefined at both ends of the
%   range (worst rank), CV decreases with every added cluster, so the ranks
%   of the true K are spread (large IQR) while a middling K gets the same
%   rank from all (IQR 0, an infinite meta-criterion). In a simulation
%   with 3 planted states, 7 of the 10 criteria had their optimum at K = 3,
%   but the meta-criterion chose a larger K. The default is the median of
%   the criteria's optima (each criterion votes for its best K; lower
%   median), which chose 3; the meta-criterion is still computed
%   (opts.k_selection = 'meta_criterion' to use it), with an IQR of 0 taken
%   as a win only when every criterion ranks that K best, and as an
%   exclusion otherwise;
% - tied criterion values get tied (average) ranks instead of ranks in the
%   order of K; NaN and infinite values (empty clusters, KL at the ends of
%   the range) get the worst rank;
% - calc_fitmeas builds two (cluster size)^2 matrices, several GB for
%   tens of thousands of windows; above opts.max_pairwise windows the
%   same KL_nrm and CV are computed without them (the sum of pairwise
%   squared distances of a cluster equals 2 N sum|x|^2 - 2 |sum x|^2), and
%   tests/test_stage3.m checks that both give the same values;
% - eucdist of CVIK can return complex values when rounding makes a squared
%   distance negative; only the real part is kept;
% - every criterion and rank is returned (eval.table) so the choice can be checked.
function eval = calc_criteria_ignoring_no_members(X,A_all,L_all,K_range,opts)
if nargin < 5, opts = struct(); end
if ~isfield(opts, 'polarity'), opts.polarity = 'ignore'; end
if ~isfield(opts, 'max_pairwise'), opts.max_pairwise = 10000; end
X = double(X);
K_range = K_range(:)';

%% Remove empty clusters, align polarity
for i = 1:length(A_all)
    maps = A_all{i,1};
    isNonZeroColumn = any(maps, 1);
    index_labels = find(isNonZeroColumn);
    labels = L_all{i,1}(:)';
    if length(index_labels) ~= size(maps,2)
        tmp_labels = zeros(size(labels));
        for l = 1:numel(index_labels)
            tmp_labels(labels == index_labels(l)) = l;
        end
        labels = tmp_labels;
    end
    A_kept{i,1} = maps(:, index_labels); %#ok<AGROW>
    L_kept{i,1} = labels; %#ok<AGROW>
end
if strcmp(opts.polarity, 'ignore')
    % polarity of each window for each solution (sign of its fit to its map)
    sgn = cell(length(A_all), 1);
    for i = 1:length(A_all)
        Z = A_kept{i}' * X;                          % fit of every window to every map (K x N,
        s = sign(Z(L_kept{i}(:)' + size(Z, 1) * (0:size(X, 2) - 1)));   % no C x N array A(:, L))
        s(s == 0) = 1;
        sgn{i} = s;
    end
else
    sgn = repmat({ones(1, size(X, 2))}, length(A_all), 1);
end

%% Compute criteria
if max(cellfun(@(L) max(accumarray(L(:), 1)), L_kept)) <= opts.max_pairwise && ~strcmp(opts.polarity, 'ignore')
    [~, KL_nrm, ~, CV, ~] = calc_fitmeas(X,A_kept,L_kept);
else
    [KL_nrm, CV] = fitmeas_aligned(X, A_kept, L_kept, sgn, opts.max_pairwise);
end

%eval.KL = KL;
eval.KL_nrm = KL_nrm;
%eval.W = W;
eval.CV = CV;
%eval.GEV = GEV;

%DXX = pdist2(X',X',"euclidean");

for i = 1:length(A_all)
    labels = L_kept{i}';
    Xi = (X .* sgn{i})';                              % windows x features, aligned
    currentClustNum = size(A_kept{i}, 2);

    ch(i,1) = real(cvi_index('ch', labels, Xi, currentClustNum)); %#ok<AGROW>
    db2(i,1) = real(cvi_index('db2', labels, Xi, currentClustNum)); %#ok<AGROW>
    pbm(i,1)   = real(cvi_index('pbm', labels, Xi, currentClustNum)); %#ok<AGROW>
    sdbw(i,1)   = real(cvi_index('sdbw', labels, Xi, currentClustNum)); %#ok<AGROW>
    sf(i,1)   = real(cvi_index('sf', labels, Xi, currentClustNum)); %#ok<AGROW>
    sv(i,1)   = real(cvi_index('sv', labels, Xi, currentClustNum)); %#ok<AGROW>
    xb(i,1)   = real(cvi_index('xb', labels, Xi, currentClustNum)); %#ok<AGROW>
    wb(i,1)   = real(cvi_index('wb', labels, Xi, currentClustNum)); %#ok<AGROW>
    Xi = []; %#ok<NASGU>                              % freed before the next copy
end

%eval.sil = sil;
eval.ch = ch;
eval.db2 = db2;
eval.pbm = pbm;
eval.sdbw = sdbw;
eval.sf = sf;
eval.sv = sv;
eval.xb = xb;
eval.wb = wb;

%% Create meta-criterion
critList = fieldnames(eval);
rnkCrit = [];
for j=1:length(critList)
    currentCrit = critList{j};
    % define if the criteria is based on the highest or lowest values
    switch currentCrit
        case {'KL','KL_nrm','GEV','ch','pbm','sf','sv'}
            ord = 'mx';
        case {'W','CV','wb','xb','sdbw','db2'}
            ord = 'mn';
        otherwise
            [~,ord] = cviconfig(currentCrit);
    end
    valCrit = eval.(currentCrit)(:);
    % rank of each solution: the best value gets the highest rank; ties share
    % their average rank; NaN or infinite values get the lowest rank
    if strcmpi(ord,'mn'), valCrit = -valCrit; end
    bad = ~isfinite(valCrit);
    tmpRnk = ones(size(valCrit));
    if any(~bad)
        tmpRnk(~bad) = tiedrank(valCrit(~bad)) + nnz(bad);
    end
    tmpRnk(bad) = 1;
    rnkCrit = cat(2,rnkCrit,tmpRnk);
end

% For each cluster solution, compute the MetaCriterion, based on IQM and
% IQR of the ranking
IQRCrit = zeros(1, size(rnkCrit,1)); IQMCrit = IQRCrit; MetaCrit = IQRCrit;
for i = 1:size(rnkCrit,1)
    tmpSortedRnk = rnkCrit(i,:);
    q1 = quantile(tmpSortedRnk, 0.25);
    q3 = quantile(tmpSortedRnk, 0.75);
    iqrRanks = tmpSortedRnk(tmpSortedRnk >= q1 & tmpSortedRnk <= q3);
    IQRCrit(i) = iqr(tmpSortedRnk);
    IQMCrit(i) = mean(iqrRanks);
    MetaCrit(i) = IQMCrit(i)^2 / IQRCrit(i);
end

MetaCrit(K_range<3) = nan;

% (a) the meta-criterion: the max value of the MetaCriterion; a
% solution ranked identically by every criterion (IQR 0) wins only if every
% criterion ranks it best, and is excluded otherwise
unanimous = isinf(MetaCrit) & all(rnkCrit == size(rnkCrit, 1), 2)';
if any(unanimous)
    indMeta = find(unanimous, 1);
else
    MetaCrit(isinf(MetaCrit)) = nan;
    [~, indMeta] = max(MetaCrit);
end
% (b) median vote: each criterion's optimum (NaN values ignored), lower median
votes = nan(1, numel(critList));
for j = 1:numel(critList)
    v = eval.(critList{j})(:);
    v(K_range(:) < 3) = NaN;
    if all(~isfinite(v)), continue; end
    v(~isfinite(v)) = NaN;
    switch critList{j}
        case {'KL','KL_nrm','GEV','ch','pbm','sf','sv'}, [~, votes(j)] = max(v);
        otherwise,                                       [~, votes(j)] = min(v);
    end
end
vs = sort(votes(~isnan(votes)));
indVote = vs(ceil(numel(vs) / 2));
if isfield(opts, 'k_selection') && strcmp(opts.k_selection, 'meta_criterion')
    indOptClu = indMeta;
else
    indOptClu = indVote;
end
optClu = K_range(indOptClu);
eval.votes = K_range(votes(~isnan(votes)));
eval.optClu_vote = K_range(indVote);
eval.optClu_meta = K_range(indMeta);

eval.IQRCrit = IQRCrit;
eval.IQMCrit = IQMCrit;
eval.rnkCrit = rnkCrit;
eval.MetaCrit = MetaCrit;
eval.optClu = optClu;
eval.optNumClu = optClu;
eval.indOptClu = indOptClu;
eval.critList = critList';
eval.table = [table(K_range', cellfun(@(A) size(A, 2), A_kept), 'VariableNames', {'K', 'K_with_members'}), ...
    array2table(cell2mat(cellfun(@(c) eval.(c)(:), critList', 'UniformOutput', false)), 'VariableNames', critList'), ...
    array2table(rnkCrit, 'VariableNames', strcat('rank_', critList')), ...
    table(IQMCrit', IQRCrit', MetaCrit', 'VariableNames', {'IQM', 'IQR', 'MetaCrit'})];
end


function [KL_nrm, CV] = fitmeas_aligned(X, A_all, L_all, sgn, max_pairwise) %#ok<INUSD>
% KL_nrm and CV of calc_fitmeas (Murray et al. 2008; Microstate EEGlab
% toolbox), on the windows aligned with their maps, without the cluster x
% cluster matrices: the sum over pairs of a cluster of |xi - xj|^2 equals
% 2 Nk sum|xi|^2 - 2 |sum xi|^2.
[C, N] = size(X);
NKs = numel(A_all);
M = nan(NKs, 1); CV = nan(NKs, 1);
for K_ind = 1:NKs
    A = A_all{K_ind};
    L = L_all{K_ind}(:)';
    K = size(A, 2);
    nrm = ((C - 1) / (C - 1 - K)) ^ 2;
    fit2 = 0;                                     % sum of squared fits, cluster by cluster
    for k = 1:K                                   % (no C x N array A(:, L))
        fit2 = fit2 + sum((A(:, k)' * X(:, L == k)) .^ 2);
    end
    CV(K_ind) = nrm * (sum(X(:) .^ 2) - fit2) / (N * (C - 1));
    W = 0;
    for k = 1:K
        Yk = X(:, L == k) .* sgn{K_ind}(L == k);     % this cluster's windows, aligned
        Nk = size(Yk, 2);
        if Nk == 0, continue; end
        Dk = 2 * Nk * sum(Yk(:) .^ 2) - 2 * sum(sum(Yk, 2) .^ 2);
        W = W + Dk / (2 * Nk);
    end
    M(K_ind) = W * K ^ (2 / C);
end
KL_nrm = nan(NKs, 1);
if NKs >= 3
    d = nan(NKs, 1);
    KL_top = nan(NKs, 1);
    KL_bottom = nan(NKs, 1);
    d(1:end-1) = M(1:end-1) - M(2:end);
    KL_top(2:end) = d(1:end-1) - d(2:end);
    KL_bottom(2:end) = M(1:end-1);
    KL_nrm = KL_top ./ KL_bottom;
    KL_nrm([false; d(1:end-1) < 0]) = 0;
    KL_nrm([false; d(1:end-1) < d(2:end)]) = 0;
    KL_nrm([1 end]) = nan;
end
end
