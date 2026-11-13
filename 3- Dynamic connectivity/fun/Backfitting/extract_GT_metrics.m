function [res] = extract_GT_metrics(opt, ind_tw, state_maps, cmat_allstr, n_subs)
%EXTRACT_GT_METRICS Graph metrics of each state's windows, per subject (BCT).
%   res = extract_GT_metrics(opt, ind_tw, state_maps, cmat_allstr, n_subs)
%   opt.cCAT     number of kept states
%   Output fields (one cell per subject, 1 x cCAT each):
%   MeanStrength, StrengthStdDev, StrengthCoeffVar, MeanClustCoeff,
%   ClustCoeffStdDev, ClustCoeffCoeffVar, MeanCPL, CPLStdDev, CPLCoeffVar,
%   MSClass; and MapsStrength, MapsClustCoeff, MapsCPL for the state maps.
%   BCT measures (strengths_und, clustering_coef_wu,
%   weight_conversion 'lengths' + distance_wei + charpath). Details:
%   - the metrics of a state are those of every window labelled with it;
%   - a state without windows gets NaN;
%   - small-worldness is not computed: the binarised matrix is complete
%     (every wPLI > 0), so its small-worldness is always the same value,
%     and the weighted version is about 1 in every window of real
%     recordings (see gt_window_metrics);
%   - every window's metrics are computed once, in batches
%     (gt_window_metrics: BCT's definitions, shortest paths by a batched
%     Floyd-Warshall that equals distance_wei and is many times faster);
%     opt.window_metrics passes them precomputed (shared by raw and
%     smoothed labels).
nClasses = opt.cCAT;
names = {'MeanStrength', 'StrengthStdDev', 'StrengthCoeffVar', 'MeanClustCoeff', 'ClustCoeffStdDev', ...
    'ClustCoeffCoeffVar', 'MeanCPL', 'CPLStdDev', 'CPLCoeffVar', 'MSClass'};
for f = names, res.(f{1}) = cell(1, n_subs); end
for s = 1:n_subs
    MSClass = ind_tw{s}(:);
    if isfield(opt, 'window_metrics') && numel(opt.window_metrics) == n_subs
        Gw = opt.window_metrics{s};                   % computed once, shared by raw and smoothed labels
    else
        Gw = gt_window_metrics(cmat_allstr{s});
    end
    stats = {Gw.strength, 'Strength'; Gw.clustering, 'ClustCoeff'; Gw.path_length, 'CPL'};
    for k = 1:size(stats, 1)
        v = stats{k, 1};
        m = nan(1, nClasses); sd = m;
        for c1 = 1:nClasses
            x = v(MSClass == c1);
            x = x(~isnan(x));
            if ~isempty(x), m(c1) = mean(x); end
            if numel(x) > 1, sd(c1) = std(x); end           % a SD needs two windows
        end
        stem = stats{k, 2};
        res.(['Mean' stem]){s} = m;
        res.([stem 'StdDev']){s} = sd;
        res.([stem 'CoeffVar']){s} = coeff_var(sd, m);
    end
    res.MSClass{s} = MSClass;
end
Gm = gt_window_metrics(double(state_maps(:, :, 1:nClasses)));   % positive part, as the windows
res.MapsStrength = Gm.strength';
res.MapsClustCoeff = Gm.clustering';
res.MapsCPL = Gm.path_length';
end

function cv = coeff_var(sd, m)
% coefficient of variation in %, NaN when undefined (one window, zero mean)
cv = 100 * sd ./ m;
cv(~isfinite(cv)) = NaN;
end
