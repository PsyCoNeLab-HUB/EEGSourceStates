function P = psd_point_spread(Wr, Ln, vert, pos)
%PSD_POINT_SPREAD How much of each region's signal comes from its own sources (the resolution of the region signals).
%   P = psd_point_spread(Wr, Ln, vert, pos)
%   Wr    regions x channels: the regions' operators, so region r's signal
%         is Wr(r, :) * X (the inverse filters combined by a linear scout
%         function: the sign-flipped mean, or 'pca')
%   Ln    channels x sources: the leadfield of every source along its normal,
%         average-referenced over the channels used, as the data
%   vert  1 x regions cell: the sources of each region (get_atlas)
%   pos   sources x 3: their positions (the cortex's Vertices)
%   R = Wr * Ln (regions x sources) is the resolution matrix of the region
%   signals: row r is the cross-talk function of region r, R(r, v) its
%   signal for a unit source at v along its normal (Liu et al. 2002; Hauk
%   et al. 2011, 2022; for the regions of an atlas, Farahibozorg et al.
%   2018); column v is the point-spread function of source v. own_share and
%   kept_whole read the rows, rank_focal and rank_whole the columns. A
%   region's signal mixes its own sources with the activity that the
%   inverse spreads from elsewhere (leakage), and its own sources cancel in
%   it when their fields do (opposite walls of a sulcus). Only sources along
%   the normals are counted: with S.orientation = 'free' the operators also
%   pass activity across the normals, which R leaves out.
%   P: struct of regions x 1 columns:
%     own_share   the sum of R(r, v)^2 over the region's sources over the
%                 sum over all sources: the share of the region's signal
%                 that comes from its own sources when every source of the
%                 cortex is active, independently and with the same
%                 variance (1: nothing from elsewhere)
%     rank_focal  one unit source at the region's central source (the one
%                 nearest the mean position of its sources): the rank of
%                 the region's own signal power among all the regions' (1:
%                 its own signal is the strongest)
%     rank_whole  every source of the region active together, in phase,
%                 with the same amplitude along its normal: the same rank
%     kept_whole  that activity in the region's own signal over what it
%                 would be without cancellation: |sum of R(r, v)| / sum of
%                 |R(r, v)| over the region's sources (1: no cancellation;
%                 near 0: the region's own coherent activity almost vanishes
%                 from its signal)
%     n_sources   the number of the region's sources
%   NaN for a region without sources, and where the operators or the
%   leadfield are not numbers. Descriptive: properties of the head,
%   the inverse and the scout function (with LCMV and 'pca', also of the
%   recording's covariance), not of the activity.
Wr = double(Wr);  Ln = double(Ln);
K = numel(vert);
if size(Wr, 1) ~= K
    error('psd_point_spread:size', '%d region operators for %d regions', size(Wr, 1), K);
end
if size(Wr, 2) ~= size(Ln, 1)
    error('psd_point_spread:size', 'The operators have %d channels, the leadfield %d', size(Wr, 2), size(Ln, 1));
end
R = Wr * Ln;                                          % regions x sources
total = sum(R .^ 2, 2);
P = struct('own_share', nan(K, 1), 'rank_focal', nan(K, 1), 'rank_whole', nan(K, 1), ...
    'kept_whole', nan(K, 1), 'n_sources', cellfun(@numel, vert(:)));
for r = 1:K
    v = vert{r}(:);
    if isempty(v), continue; end
    own = R(r, v);
    if total(r) > 0, P.own_share(r) = sum(own .^ 2) / total(r); end
    [~, c] = min(sum((pos(v, :) - mean(pos(v, :), 1)) .^ 2, 2));   % the central source
    P.rank_focal(r) = rank_of(R(:, v(c)) .^ 2, r);
    P.rank_whole(r) = rank_of(sum(R(:, v), 2) .^ 2, r);
    a = sum(abs(own));
    if a > 0, P.kept_whole(r) = abs(sum(own)) / a; end
end
end

function k = rank_of(power, r)
% the rank of region r's power among all (1: the largest; ties share the
% best rank; NaN when its power is not a number)
if isnan(power(r)), k = NaN; return; end
k = 1 + nnz(power > power(r));
end
