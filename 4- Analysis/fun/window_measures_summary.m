function [P, BS, BR, min_rec] = window_measures_summary(R, K, min_windows)
%WINDOW_MEASURES_SUMMARY Recording summaries of the window measures, and the measures in each state.
%   [P, BS, BR, min_rec] = window_measures_summary(R, K, min_windows)
%   R  struct array, one element per recording: F (windows x measures),
%      names (measure names), conn (each window's mean connectivity),
%      labels (each window's state, 1..K; empty: no states); optional:
%      Preg (windows x regions, each region's log10 band power) and group
%      (the recording's group name)
%   P  one row per recording: mean_<m> and sd_<m> of every measure over
%      the windows (missing windows left out); r_power_conn, the correlation
%      of the window's band power ('power') with its mean connectivity
%      within the recording; resid_sd_conn, the SD of the mean connectivity
%      left after a quadratic fit on that power (how variable connectivity
%      is beyond what power changes give)
%   BS one row per measure and state: z, the state's mean minus the
%      recording's mean in SDs of the recording, averaged over the
%      recordings with at least min_windows windows in the state; t, that
%      mean over its standard error; n; eta2, the share of a measure's
%      variance within a recording that the states explain (median over
%      recordings), the same for every state of a measure; described, n
%      at least MIN_REC (z and t are NaN otherwise: a state seen in one or
%      two recordings is not described)
%   BR one row per region, state and group ("all", then each group of
%      R.group): the same z, t, n and eta2 for each region's power (Preg);
%      region is the column of Preg, described against the group's own
%      MIN_REC. Empty without Preg or states.
%      Descriptive: which regions are stronger in a state (the region-level
%      analogue of the source maps of EEG microstates); not tested
%   min_rec  the recordings a state needs to be described: a quarter of
%      the recordings with labels, at least 3
%   The states of a continuum may still follow power, frequency or
%   artefacts: eta2 and z say how much they do.
n = numel(R);
names = string(R(1).names);
m = numel(names);
P = table();
for j = 1:m
    P.("mean_" + names(j)) = arrayfun(@(r) mean(double(r.F(:, j)), 'omitnan'), R(:));
    P.("sd_" + names(j)) = arrayfun(@(r) std(double(r.F(:, j)), 'omitnan'), R(:));
end
ip = find(names == "power", 1);
P.r_power_conn = nan(n, 1);  P.resid_sd_conn = nan(n, 1);
if ~isempty(ip)
    for s = 1:n
        p = double(R(s).F(:, ip));  c = double(R(s).conn(:));
        ok = ~isnan(p) & ~isnan(c);
        if nnz(ok) < 4, continue; end
        P.r_power_conn(s) = corr(p(ok), c(ok));
        x = p(ok) - mean(p(ok));
        X = [ones(nnz(ok), 1), x, x .^ 2];
        P.resid_sd_conn(s) = std(c(ok) - X * (X \ c(ok)));
    end
end
BS = table();
BR = table();
min_rec = NaN;
if isempty(K) || K < 1 || all(arrayfun(@(r) isempty(r.labels), R)), return; end
min_rec = needed(nnz(arrayfun(@(r) ~isempty(r.labels), R)));
rows = {};
for j = 1:m
    cz = nan(n, K);  eta = nan(n, 1);
    for s = 1:n
        l = double(R(s).labels(:));
        if isempty(l), continue; end
        x = double(R(s).F(:, j));
        ok = ~isnan(x);  x = x(ok);  l = l(ok);
        if numel(x) < 2 || std(x) == 0, continue; end
        mu = mean(x);  sd = std(x);
        ssb = 0;
        for k = 1:K
            in = l == k;
            if nnz(in) >= min_windows, cz(s, k) = (mean(x(in)) - mu) / sd; end
            if any(in), ssb = ssb + nnz(in) * (mean(x(in)) - mu) ^ 2; end
        end
        eta(s) = ssb / sum((x - mu) .^ 2);
    end
    for k = 1:K
        v = cz(~isnan(cz(:, k)), k);
        t = NaN;
        if numel(v) > 1, t = mean(v) / (std(v) / sqrt(numel(v))); end
        rows(end + 1, :) = {names(j), k, mean(v), t, numel(v), median(eta, 'omitnan')}; %#ok<AGROW>
    end
end
BS = cell2table(rows, 'VariableNames', {'measure', 'state', 'z', 't', 'n', 'eta2'});
BS.described = BS.n >= min_rec;
BS.z(~BS.described) = NaN;  BS.t(~BS.described) = NaN;
if isfield(R, 'Preg') && ~all(arrayfun(@(r) isempty(r.Preg), R))
    BR = by_region(R, K, min_windows);
end
end

function BR = by_region(R, K, min_windows)
% z, t, n and eta2 of each region's power (Preg) in each state, as BS,
% over all recordings and over each group's
n = numel(R);
labelled = arrayfun(@(r) ~isempty(r.labels), R(:));
nr = max(arrayfun(@(r) size(r.Preg, 2), R));
cz = nan(n, K, nr);  eta = nan(n, nr);
for s = 1:n
    l = double(R(s).labels(:));
    X = double(R(s).Preg);
    if isempty(l) || isempty(X) || size(X, 1) ~= numel(l), continue; end
    ok = all(~isnan(X), 2);
    X = X(ok, :);  l = l(ok);
    if size(X, 1) < 2, continue; end
    mu = mean(X, 1);  sd = std(X, 0, 1);
    ssb = zeros(1, size(X, 2));
    for k = 1:K
        in = l == k;
        if ~any(in), continue; end
        d = mean(X(in, :), 1) - mu;
        if nnz(in) >= min_windows, cz(s, k, 1:size(X, 2)) = d ./ sd; end
        ssb = ssb + nnz(in) * d .^ 2;
    end
    e = ssb ./ sum((X - mu) .^ 2, 1);
    e(sd == 0) = NaN;
    eta(s, 1:size(X, 2)) = e;
end
grp = repmat("", n, 1);
if isfield(R, 'group'), grp = arrayfun(@(r) string(r.group), R(:)); end
sets = ["all"; unique(grp(grp ~= ""))];
rows = cell(numel(sets), 1);
for g = 1:numel(sets)
    sel = true(n, 1);
    if sets(g) ~= "all", sel = grp == sets(g); end
    Z = cz(sel, :, :);
    m = reshape(mean(Z, 1, 'omitnan'), K, nr);       % states x regions
    c = reshape(sum(~isnan(Z), 1), K, nr);
    sd = reshape(std(Z, 0, 1, 'omitnan'), K, nr);
    t = m ./ (sd ./ sqrt(c));
    t(c < 2) = NaN;
    ok = c >= needed(nnz(sel & labelled));               % the group's own minimum
    m(~ok) = NaN;  t(~ok) = NaN;
    e2 = median(eta(sel, :), 1, 'omitnan');
    [st, rg] = ndgrid(1:K, 1:nr);
    rows{g} = table(rg(:), st(:), repmat(sets(g), K * nr, 1), m(:), t(:), c(:), ...
        reshape(repmat(e2, K, 1), [], 1), ok(:), 'VariableNames', {'region', 'state', 'group', 'z', 't', 'n', 'eta2', 'described'});
end
BR = vertcat(rows{:});
end

function m = needed(n_labelled)
% recordings a state needs to be described: a quarter of those with labels, at least 3
m = max(3, ceil(n_labelled / 4));
end
