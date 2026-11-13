function L = MicroSmoothConn(X, A, smooth_type, opts, n_subs)
%MICROSMOOTHCONN Temporal smoothing of state labels: rejection of short segments.
%   L = MicroSmoothConn(X, A, 'reject segments', opts, n_subs)
%   X       cell (1 x n_subs) of nROI x nROI x nWindows connectivity
%   A       nROI x nROI x K state maps
%   opts.minTime   segments of 1 .. minTime windows are rejected (default 3)
%   opts.method    clustering_method: the clustering's similarity (state_similarity;
%                  default modkmeans, cosine, polarity ignored)
%   opts.polarity  without opts.method: 0 ignore polarity (default), 1 signed
%   opts.pieces    cell, per subject: continuous piece of each window
%                  (load_and_concatenate); each piece is smoothed on its own
%   L{s}    1 x nWindows labels
%   Adapted in 2026 from Poulsen et al.'s Microstate EEGlab toolbox
%   ('reject segments' of its MicroSmooth; Copyright (C) 2017 A. T.
%   Poulsen, GPL-2.0-or-later). Differences from MicroSmooth:
%   - labels start from the backfitting rule (best state by the clustering
%     similarity) instead of being recomputed with another measure;
%   - each short segment is split at the single point that best fits the
%     two neighbouring states, the first part joining the preceding segment
%     and the second the following one. MicroSmooth moves each window to
%     its "next best" state, which can be a state found nowhere nearby,
%     creates new short segments and can loop; here every step removes
%     one segment and creates none, so the loop always ends;
%   - the shortest segment goes first and, among equally short ones, the
%     one whose relabelling costs least similarity, so the result does not
%     depend on the direction of the scan;
%   - the edge index is the fixed lower triangle;
%   - a recording cut by rejected stretches is smoothed piece by piece, so
%     no segment is merged across a cut.
%   MicroSmooth's 'windowed' smoothing is not included.
if ~strcmp(smooth_type, 'reject segments')
    error('MicroSmoothConn:type', 'Only ''reject segments'' is used by the pipeline');
end
if ~isfield(opts, 'minTime'), opts.minTime = 3; end
if ~isfield(opts, 'polarity'), opts.polarity = 0; end
if ~isfield(opts, 'method')                           % the clustering's similarity (state_similarity)
    opts.method = clustering_method('modkmeans');
    if opts.polarity, opts.method.polarity = 'signed'; end
end
L = cell(1, n_subs);
for s = 1:n_subs
    cmat_sub = X{1, s};
    n_rois = size(cmat_sub, 1);
    index = find(tril(true(n_rois), -1));
    D = double(reshape(cmat_sub, n_rois * n_rois, []));
    M = reshape(A, n_rois * n_rois, []);
    Sim = state_similarity(M(index, :), D(index, :), opts.method)';   % nWindows x K, the clustering's similarity
    [~, lab] = max(Sim, [], 2);
    pc = ones(numel(lab), 1);
    if isfield(opts, 'pieces') && numel(opts.pieces) >= s, pc = opts.pieces{s}(:); end
    for p = unique(pc)'
        in = pc == p;
        lab(in) = reject_segments(lab(in), Sim(in, :), opts.minTime);
    end
    L{s} = lab';
end
end

function lab = reject_segments(lab, Sim, max_len)
% Order-independent rejection of short segments: while a segment
% of at most max_len windows remains (and there is more than one segment),
% the shortest one is removed; among equally short ones, the one whose
% relabelling loses the least similarity (cost) goes first, and only exact
% ties of cost go by position (the earliest). An interior
% segment is split at the cut that best fits its two neighbours (first part
% to the preceding state, the rest to the following one); a segment at an
% edge joins its only neighbour. A rule that takes the left-most short
% segment first depends on the direction of the scan; this one gives the
% same labels in both directions (test).
lab = lab(:);
while true
    [st, len] = runs(lab);
    if numel(st) < 2, break; end
    short = find(len <= max_len);
    if isempty(short), break; end
    cand = short(len(short) == min(len(short)));
    costs = zeros(numel(cand), 1);
    repl = cell(numel(cand), 1);
    for i = 1:numel(cand)
        [costs(i), repl{i}] = removal(cand(i), st, len, lab, Sim);
    end
    [~, j] = min(costs);                         % exact ties: the earliest (FIX_PLAN M1)
    q = cand(j);
    lab(st(q):st(q) + len(q) - 1) = repl{j};
end
end

function [cost, new] = removal(q, st, len, lab, Sim)
% cost (similarity lost) and new labels of removing segment q
idx = (st(q):st(q) + len(q) - 1)';
own = sum(Sim(idx, lab(st(q))));
if q == 1 || q == numel(st)
    if q == 1, nb = lab(st(2)); else, nb = lab(st(q - 1)); end
    new = repmat(nb, numel(idx), 1);
    cost = own - sum(Sim(idx, nb));
    return
end
prev = lab(st(q - 1));
next = lab(st(q + 1));
sp = cumsum([0; Sim(idx, prev)]);
sn = cumsum([0; Sim(idx, next)]);
fit = sp + (sn(end) - sn);                       % fit(c): c-1 windows to prev, the rest to next
[best, c] = max(fit);
new = [repmat(prev, c - 1, 1); repmat(next, numel(idx) - c + 1, 1)];
cost = own - best;
end

function [starts, lens] = runs(lab)
change = [true; diff(lab(:)) ~= 0];
starts = find(change);
lens = diff([starts; numel(lab) + 1]);
end
