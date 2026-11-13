function [P, coef, lat, r_axes] = state_free_summary(R, nodes)
%STATE_FREE_SUMMARY Per-recording state-free features from the windows of each recording (state_free_features).
%   [P, coef, lat, r_axes] = state_free_summary(R, nodes)
%   R      struct array, one per recording: conn (windows x 1, mean
%          connectivity of each window), strength (windows x regions, mean
%          edge of each region), clustering, path_length (windows x 1),
%          lag1, lag3 (lags in windows), ok1, ok3 (windows whose window
%          lag1 / lag3 later is in the same continuous piece)
%   nodes  region table matched to the regions (load_network_table), with
%          x_mni, y_mni, z_mni for the gradient axes; empty: no axes
%   P      one row per recording (features of state_free_features)
%   coef   loadings of the first components (regions x up to 3); lat their
%          share of the change of node strength; r_axes their correlation
%          with the front, up and left axes (NaN without axes)
n = numel(R);
nr = size(R(1).strength, 2);
P = table();
P.mean_conn = arrayfun(@(r) mean(r.conn), R(:));
P.sd_conn = arrayfun(@(r) std(r.conn), R(:));
P.cv_conn = 100 * P.sd_conn ./ abs(P.mean_conn);   % |mean|: as surrogate_variability and
                                                    % split_half_reliability (a signed measure's mean can be < 0)
P.ac_conn = arrayfun(@(r) acf(r.conn, r.lag1, r.ok1), R(:));
P.ac3s_conn = arrayfun(@(r) acf(r.conn, r.lag3, r.ok3), R(:));
for m = ["clustering", "path_length"]
    P.("sd_" + m) = arrayfun(@(r) std(r.(m), 'omitnan'), R(:));
    P.("cv_" + m) = 100 * P.("sd_" + m) ./ abs(arrayfun(@(r) mean(r.(m), 'omitnan'), R(:)));
end
% change of node strength from the recording's mean; components pooled
D = arrayfun(@(r) r.strength - mean(r.strength, 1), R(:), 'UniformOutput', false);
Dall = cat(1, D{:});
nc = min(3, nr);
[coef, ~, lat] = pca(Dall, 'Centered', false, 'NumComponents', nc);
lat = lat / sum(sum(Dall .^ 2) / (size(Dall, 1) - 1));   % share of the change of node strength
has_axes = ~isempty(nodes) && height(nodes) == nr && ...
    all(ismember({'x_mni', 'y_mni', 'z_mni'}, nodes.Properties.VariableNames));
r_axes = nan(nc, 3);
if has_axes
    unit = @(v) (v - mean(v)) / norm(v - mean(v));
    Ax = [unit(nodes.y_mni), unit(nodes.z_mni), unit(double(nodes.x_mni < 0))];   % front, up, left
    r_axes = corr(coef, Ax);
end
for c = 1:nc                                             % sign convention (state_free_features)
    if all(coef(:, c) >= 0) || all(coef(:, c) <= 0)
        flip = sum(coef(:, c)) < 0;
    elseif has_axes
        [~, a] = max(abs(r_axes(c, :)));
        flip = r_axes(c, a) < 0;
    else
        [~, i] = max(abs(coef(:, c)));
        flip = coef(i, c) < 0;
    end
    if flip, coef(:, c) = -coef(:, c);  r_axes(c, :) = -r_axes(c, :); end
end
names = "pc" + (1:nc);
B = coef;
if has_axes
    names = ["front", "up", "left", names];
    B = [Ax, coef];
    grand = mean(cell2mat(arrayfun(@(r) mean(r.strength, 1), R(:), 'UniformOutput', false)), 1);
    pos = cell2mat(arrayfun(@(r) (mean(r.strength, 1) - grand) * Ax, R(:), 'UniformOutput', false));
    P.pos_front = pos(:, 1);  P.pos_up = pos(:, 2);  P.pos_left = pos(:, 3);
end
for j = 1:numel(names)
    sc = cellfun(@(d) d * B(:, j), D, 'UniformOutput', false);
    P.("sd_" + names(j)) = cellfun(@std, sc);
    P.("ac_" + names(j)) = arrayfun(@(s) acf(sc{s}, R(s).lag1, R(s).ok1), (1:n)');
    P.("ac3s_" + names(j)) = arrayfun(@(s) acf(sc{s}, R(s).lag3, R(s).ok3), (1:n)');
end
end

function a = acf(x, lag, ok)
% autocorrelation at lag over the pairs of windows of the same piece
x = x(:) - mean(x);
i = find(ok(1:max(0, numel(x) - lag)));
if numel(i) < 10 || ~any(x), a = NaN; return; end
a = mean(x(i) .* x(i + lag)) / mean(x .^ 2);
end
