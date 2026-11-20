function T = state_pieces(S, tag)
%STATE_PIECES How cut each recording of the states is, and a warning when the groups differ (stage 4).
%   T = state_pieces(S, tag): for the states of stage 3 (CAT_IC_dyn_<tag>.mat),
%   per recording: its windows, the continuous pieces they lie in
%   (n_pieces; cuts at boundary events, removed bad, flat or NaN stretches)
%   and the median number of windows per piece. Written to Statistical
%   analysis/<tag>/state_pieces.csv. Mean duration, occurrence, the
%   duration statistics and DwellCoVRatio count only the segments that
%   start and end inside a piece (the MicroStats convention: the first and
%   last segment of a piece are cut by its edges). Long segments are cut
%   more often, so these measures are shorter, and occurrences more
%   frequent, in recordings cut into more or shorter pieces, with the same
%   dynamics (a mean dwell of 15 windows read as 10 in pieces of 60
%   windows, as 5 in pieces of 20); coverage counts every window and is
%   not affected. A warning (state_pieces:groups) when two groups differ
%   in the number of pieces per recording or in their median length
%   (rank-sum p < 0.05, or medians more than 10% apart), as
%   static_analysis warns when they differ in the duration analysed.
%   Nothing without the states of tag.
T = table();
f = fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']);
if ~isfile(f), return; end                           % no states: their families say so
x = load(f, 'results');
res = x.results;
n = numel(res.subjects);
windows = zeros(n, 1);  n_pieces = zeros(n, 1);  median_piece = zeros(n, 1);
for i = 1:n
    p = ones(res.sub_trials(i), 1);
    if isfield(res, 'pieces') && numel(res.pieces) >= i && ~isempty(res.pieces{i}), p = res.pieces{i}(:); end
    [~, ~, k] = unique(p);
    len = accumarray(k, 1);
    windows(i) = numel(p);
    n_pieces(i) = numel(len);
    median_piece(i) = median(len);
end
group = string(res.groups(:));
T = table(string(res.subjects(:)), group, windows, n_pieces, median_piece, ...
    'VariableNames', {'recording', 'group', 'windows', 'n_pieces', 'median_piece_windows'});
out = fullfile(analysis_dir(S), 'Statistical analysis', tag);
if ~isfolder(out), mkdir(out); end
writetable(T, fullfile(out, 'state_pieces.csv'));
if all(n_pieces == 1), return; end                   % no recording is cut
g = unique(group, 'stable');
for a = 1:numel(g) - 1
    for b = a + 1:numel(g)
        ia = group == g(a);  ib = group == g(b);
        if nnz(ia) < 2 || nnz(ib) < 2, continue; end
        what = strings(0, 1);
        for m = {'n_pieces', 'median_piece_windows'}
            va = T.(m{1})(ia);  vb = T.(m{1})(ib);
            p = ranksum(va, vb);
            if p < 0.05 || abs(median(va) - median(vb)) > 0.1 * median([va; vb])
                what(end + 1) = sprintf('%s median %g vs %g (rank-sum p = %.3f)', m{1}, median(va), median(vb), p); %#ok<AGROW>
            end
        end
        if isempty(what), continue; end
        warning('state_pieces:groups', ['%s: %s and %s are cut differently (%s). Mean duration, occurrence and ' ...
            'DwellCoVRatio count only the segments inside a piece, so they are shorter (occurrence higher) in ' ...
            'the group cut into more or shorter pieces, with the same dynamics; coverage is not affected. ' ...
            'Compare equally cut stretches (S.core_start, S.core_duration) or read these measures with ' ...
            'state_pieces.csv'], tag, g(a), g(b), strjoin(what, '; '));
    end
end
end
