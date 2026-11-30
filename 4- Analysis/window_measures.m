function [G, C, fig_err] = window_measures(S, inv, band, tag)
%WINDOW_MEASURES Band power, frequency and artefact indices of every clustered window (stage 4 family 'window_measures').
%   [G, C] = window_measures(S, inv, band, tag) measures, in each window
%   that stage 3 clustered (the windows of S.state_conn, stage 1's
%   band-pass and pieces, so the same samples), what does not come from
%   connectivity:
%     power        log10 power in the band (the recording's band edges, so
%                  IAF-anchored bands too), mean of all regions
%     power_back, power_front   the same over the back and the front third
%                  of the regions (MNI y of the region table, S.network_table)
%     front_back   power_front - power_back (the rhythm moving forward, as
%                  in drowsiness)
%     freq         the band's frequency: median over the window and the back
%                  regions (all regions without a region table) of the
%                  instantaneous frequency (phase derivative; Cohen 2014)
%     muscle       log10 30-45 Hz power at the temporal channels (FT7 FT8 T7
%                  T8 TP7 TP8 FT9 FT10 T9 T10 TP9 TP10, or T3 T4)
%     eye          log10 1-3 Hz power at the frontopolar channels (Fp1 Fpz Fp2)
%                  (a cap without these names: the channels nearest to their
%                  10-05 positions, cap_channels)
%   The channels are read and referenced as stage 1 reads them; their
%   windows are taken at the same times, NaN where a window falls in an
%   edge trimmed by the longer filters (1-3 Hz), and in every window of a
%   recording whose pieces are all too short for them. Needs the region time series
%   of stage 1 (S.save_scouts) and the recordings. Each recording is
%   then described by the mean and SD of every measure, the correlation of
%   power with the window's mean connectivity and the SD of connectivity left
%   after power (window_measures_summary), tested as one family
%   (permu_ttest_permu_corr_BNS) and written to
%   Statistical analysis/<tag>/window_measures.csv; with the raw state
%   labels of stage 3, window_measures_by_state.csv gives each measure in
%   each state and the share of its variance the states explain (eta2),
%   and window_measures_by_state_regions.csv the same for each region's
%   band power (log10, the region signals of stage 1) in each state, over
%   all recordings and per group: which regions are stronger in a state,
%   the region-level analogue of the source maps of EEG microstates
%   (descriptive, not tested; with S.figures the z of every region in
%   each state with windows, on the cortex: Network visualization/<tag>/
%   state_region_power_<tag>.png). These describe the region signals:
%   a region's signal also holds activity that the inverse spreads from
%   its neighbours, and its own sources cancel in it when their fields do,
%   so the regions with the most power in a state need not hold its
%   generators (the PSD step's region_point_spread.csv gives, per region,
%   how much of its signal comes from its own sources).
%   Why: states of a continuum can follow the rhythm's strength, vigilance
%   or artefacts rather than coupling; and connectivity measures depend on
%   the signal's power.
%   fig_err: the error of that figure if it failed (empty otherwise), so
%   that run_statistics lists it as a figure failure while the family's
%   tables and tests stand; without this output it is printed.
fig_err = [];
[subs, ids, group, files] = stage1_outputs(S, inv, band);
n = numel(files);
tag_ma = [file_tag(S.montages{1}) '_' file_tag(S.atlases{1})];
scouts = fullfile(S.results, 'Connectivity', 'Scouts time-series', subs, ['Scouts_' inv '_' tag_ma '.mat']);
miss = ~cellfun(@isfile, scouts);
if any(miss)
    error('window_measures:scouts', ['No region time series for %d recording(s) (%s ...): window measures need ' ...
        'S.save_scouts = true in stage 1'], nnz(miss), strjoin(subs(find(miss, 3)), ', '));
end
names = get_subs(S.data, S.file_pattern);
[~, stems] = cellfun(@fileparts, names, 'UniformOutput', false);
data = cellfun(@(s) fullfile(S.data, names{find(strcmp(stems, s), 1)}), subs, 'UniformOutput', false);
% region groups: back and front thirds by MNI y
w = load(files{1}, 'info');
nodes = load_network_table(S, w.info.roi_labels);
back = [];  front = [];
if ~isempty(nodes) && ismember('y_mni', nodes.Properties.VariableNames)
    y = nodes.y_mni;
    back = find(y <= prctile(y, 100 / 3));
    front = find(y >= prctile(y, 200 / 3));
end
ftElec = get_ftElec(S.montages{1});
co = S.co;
R = cell(n, 1);
nw = 0;
if S.parallel && parallel_available() && n > 8, nw = S.max_workers; end
if nw > 0 && isempty(gcp('nocreate')), parpool('Processes', min(nw, n)); end   % S.max_workers, not the default pool size
parfor (s = 1:n, nw)
    R{s} = one_recording(files{s}, scouts{s}, data{s}, S, co, back, front, ftElec);
end
R = [R{:}];
for s = 1:n, R(s).group = string(S.groups(group(s))); end
% raw state labels of stage 3
K = [];
x = fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']);
if isfile(x)
    check_state_outputs(S, tag);                     % the states of these settings and stage 1 outputs
    res = load(x, 'results');
    res = res.results;
    K = size(res.maps, 3);
    Kw = K;                                          % the states with windows (drawn), as the other
    if isfield(res, 'mean_wpli_maps'), Kw = size(res.mean_wpli_maps, 3); end   % figures: the first Kw
    e = cumsum([0, res.sub_trials(:)']);
    for i = 1:numel(res.subjects)
        s = find(strcmp(subs, res.subjects{i}));
        if ~isscalar(s), continue; end
        if e(i + 1) - e(i) ~= size(R(s).F, 1)            % other windows: other stage 1 outputs than the states'
            error('window_measures:windows', ['%s: %d windows in its stage 1 outputs, %d in the states of %s: ' ...
                'the states were made from other stage 1 outputs (run the states again, ' ...
                'run_full_pipeline(S, ''from'', 3))'], res.subjects{i}, size(R(s).F, 1), e(i + 1) - e(i), tag);
        end
        R(s).labels = double(res.labels(e(i) + 1:e(i + 1)));
    end
end
[P, BS, BR, min_rec] = window_measures_summary(R, K, S.network_tests.min_windows);
P = [table(string(ids(:)), 'VariableNames', {'id'}), P];
out = fullfile(analysis_dir(S), 'Statistical analysis', tag);
if ~isfolder(out), mkdir(out); end
writetable(P, fullfile(out, 'window_measures.csv'));
if height(BS)
    writetable(BS, fullfile(out, 'window_measures_by_state.csv'));
    [e2, i2] = unique(BS.measure, 'stable');
    fprintf('Window measures of %d recordings; share of their variance within recordings the %d states explain (eta2): %s\n', ...
        n, K, strjoin(compose('%s %.3f', e2, BS.eta2(i2)), ', '));
    % recordings with at least min_windows windows in each state: a state is
    % described (z, t) only with at least min_rec of them
    ns = BS.n(BS.measure == BS.measure(1));
    few = find(ns < min_rec)';
    fprintf('  recordings with at least %d windows in each state (described from %d): %s\n', ...
        S.network_tests.min_windows, min_rec, strjoin(compose('state %d: %d', [1:K; ns(:)']'), ', '));
    if ~isempty(few)
        warning('window_measures:few_recordings', ['%s: %d of %d states have fewer than %d recordings with at ' ...
            'least %d windows in them (states %s): their window measures and region power by state are not ' ...
            'described (z and t NaN in window_measures_by_state*.csv). Fewer states (S.k_fixed) or longer ' ...
            'recordings give each state more windows'], tag, numel(few), K, min_rec, S.network_tests.min_windows, ...
            mat2str(few));
    end
    if height(BR)
        roi = string(w.info.roi_labels(:));
        BR.region = roi(BR.region);
        writetable(BR, fullfile(out, 'window_measures_by_state_regions.csv'));
        A = BR(BR.group == "all", :);
        for k = 1:K
            Ak = sortrows(A(A.state == k & ~isnan(A.z), :), 'z', 'descend');
            nk = max([0; A.n(A.state == k)]);
            if isempty(Ak)
                fprintf('  state %d (n = %d): not described (fewer than %d recordings)\n', k, nk, min_rec);
                continue
            end
            fprintf('  state %d (n = %d): region signals with the most power (z, descriptive): %s\n', k, nk, ...
                strjoin(compose('%s %.2f', Ak.region(1:min(3, end)), Ak.z(1:min(3, end))), ', '));
        end
        if S.figures
            try
                state_region_figure(S, A(A.state <= Kw, :), roi, Kw, tag);
            catch fig_err                            % a figure only: the tables and tests stand
                if nargout < 3, fprintf(2, 'State region power figure failed: %s\n', fig_err.message); end
            end
        end
    end
else
    fprintf('Window measures of %d recordings (no stage 3 labels for %s)\n', n, tag);
end
f = setdiff(P.Properties.VariableNames, {'id'}, 'stable');
F = table(repmat(P.id, numel(f), 1), repelem(string(f(:)), n, 1), zeros(n * numel(f), 1), ...
    reshape(P{:, f}, [], 1), 'VariableNames', {'id', 'feature', 'state', 'value'});
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'window_measures', out, struct('band', band));   % (power: not adjusted for itself)
end

function r = one_recording(cmats_file, scouts_file, data_file, S, co, back, front, ftElec)
M = load(cmats_file, 'cmats', 'info');
Sc = check_scouts(scouts_file, M.info);                % the region signals of these windows
fs = Sc.srate;
win = M.info.windows{co};                              % the windows of the analysed measure
A = double(M.cmats{co});
[nw, nr, ~] = size(A);
E = reshape(A, nw, nr * nr);
r.conn = mean(E(:, tril(true(nr), -1)), 2);
L = double(win.samples);
first = double(win.first_sample(:))';
tc = double(win.centre_s(:))';
fmin = M.info.band_hz(1);  fmax = M.info.band_hz(2);
% the band: stage 1's band-pass and pieces, so the windows index the same samples
Sb = S;  Sb.band_ref = [];                           % anchored: the filter of stage 1 (cycles_centre)
if isfield(M.info, 'band_ref'), Sb.band_ref = M.info.band_ref; end
[y, seg] = bandpass_pieces(Sc.src_data, fs, fmin, fmax, Sc.segments, Sc.onset_s, Sb);
if ~isequal(seg, M.info.segments)
    error('window_measures:pieces', '%s: the band-passed pieces differ from stage 1''s', cmats_file);
end
P = win_mean(abs(y) .^ 2, first, L);                   % regions x windows
use = back;
if isempty(use), use = 1:nr; end
dphi = angle(y(use, 2:end) .* conj(y(use, 1:end - 1))) * fs / (2 * pi);
cut = seg(2:end, 1) - 1;                               % no derivative across a cut
dphi(:, cut(cut <= size(dphi, 2))) = NaN;
freq = nan(1, nw);
for k = 1:nw
    v = dphi(:, first(k):min(first(k) + L - 2, size(dphi, 2)));
    freq(k) = median(v(:), 'omitnan');
end
clear y dphi
r.Preg = log10(P)';                                   % windows x regions (window_measures_by_state_regions)
names = "power";
F = log10(mean(P, 1));
if ~isempty(back)
    pb = log10(mean(P(back, :), 1));  pf = log10(mean(P(front, :), 1));
    names = [names, "power_back", "power_front", "front_back"];
    F = [F; pb; pf; pf - pb];
end
% the channels, read and referenced as stage 1 reads them
eeg = get_eeg_data(data_file, S, ftElec.label);
[X, labels, ~, rep] = get_eeg_montage(eeg.data, eeg.label, ftElec.label, S.channel_subset);
sd = std(double(X), 0, 2);
flat = sd <= 1e-6 * median(sd);
if any(flat) && S.drop_flat_channels, X = X(~flat, :);  labels = labels(~flat); end
[~, stem] = fileparts(data_file);
check_cap_labels(stem, rep.left_out, labels, S.montages{1}, S, 'window_measures:cap_labels');   % as stage 1
X = double(X) - mean(double(X), 1);
if ~isequal(eeg.segments, Sc.segments)
    error('window_measures:recording', '%s: the recording''s pieces differ from the saved region time series', data_file);
end
tmp = ismember(labels, cap_channels({'FT7', 'FT8', 'T7', 'T8', 'TP7', 'TP8', 'FT9', 'FT10', 'T9', 'T10', 'TP9', ...
    'TP10', 'T3', 'T4'}, labels, ftElec));               % T3, T4: the old names of T7, T8; other names: by position
fp = ismember(labels, cap_channels({'Fp1', 'Fpz', 'Fp2'}, labels, ftElec));
muscle = nan(1, nw);  eye = nan(1, nw);
if any(tmp) && fs / 2 > 45
    muscle = log10(mean(band_power(X(tmp, :), fs, 30, 45, eeg.segments, eeg.onset_s, S, tc, L), 1));
end
if any(fp), eye = log10(mean(band_power(X(fp, :), fs, 1, 3, eeg.segments, eeg.onset_s, S, tc, L), 1)); end
r.names = [names, "freq", "muscle", "eye"];
r.F = [F; freq; muscle; eye]';
r.labels = [];
end

function state_region_figure(S, A, roi, K, tag)
% the z of every region's power in each state (A: the "all" rows of BR)
% on the cortex: one row per state (the K states with windows), seen from
% the left, above and right
out = fullfile(analysis_dir(S), 'Network visualization', tag);
if ~isfolder(out), mkdir(out); end
geo = cortex_geometry(S, struct('level', 'source', 'units', {cellstr(roi')}));
views = {'left lateral', 'dorsal', 'right lateral'};
names = {'left', 'top (L | R)', 'right'};
Z = nan(numel(roi), K);
[~, i] = ismember(A.region, roi);
Z(sub2ind(size(Z), i, A.state)) = A.z;
e = max(abs(Z(:)), [], 'omitnan');
if ~(e > 0), e = 1; end
k = [5 48 97; 33 102 172; 67 147 195; 146 197 222; 209 229 240; 247 247 247; 253 219 199; 244 165 130; ...
    214 96 77; 178 24 43; 103 0 31] / 255;                % blue - white - red (as the PSD maps)
cmap = interp1(linspace(0, 1, size(k, 1)), k, linspace(0, 1, 256));
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 3 * 230 + 110, 200 * K + 100]);
tl = tiledlayout(fig, K, 3, 'TileSpacing', 'tight', 'Padding', 'compact');
for s = 1:K
    vtx = nan(size(geo.V, 1), 1);
    in = geo.region > 0;
    vtx(in) = Z(geo.region(in), s);
    for v = 1:3
        ax = nexttile(tl);
        cortex_view(ax, geo, struct('vertex', vtx), [-e e], cmap, views{v});
        if v == 1
            label = sprintf('BNS %d', s);
            if all(isnan(Z(:, s))), label = sprintf('BNS %d: too few recordings, not described', s); end
            text(ax, 0, 1.02, label, 'Units', 'normalized', 'FontSize', 9, ...
                'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
        end
        if s == 1, title(ax, names{v}, 'FontSize', 8, 'FontWeight', 'normal'); end
    end
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = 'z (BNS - recording mean, in its SDs)';
title(tl, sprintf('%s: band power of each region''s signal in each BNS', strrep(tag, '_', ' ')), ...
    'FontSize', 10, 'Interpreter', 'none');
subtitle(tl, {'mean z over recordings; red: stronger in the BNS than in the recording overall', ...
    'descriptive, not tested; a region''s signal also holds leakage from its neighbours', ...
    '(PSD step: region_point_spread.csv)'}, 'FontSize', 8, 'Interpreter', 'none');
exportgraphics(fig, fullfile(out, ['state_region_power_' tag '.png']), 'Resolution', 200);
close(fig);
end

function m = win_mean(p, first, L)
% mean of p (rows x samples) over each window [first, first + L - 1]
c = [zeros(size(p, 1), 1), cumsum(p, 2)];
m = (c(:, first + L) - c(:, first)) / L;
end

function m = band_power(x, fs, fmin, fmax, segments, onset_s, S, tc, L)
% power of x in fmin-fmax (stage 1's band-pass) over windows of L samples
% centred at the times tc; NaN where a window is not inside one piece, and
% everywhere when no piece is long enough for this band's filter
m = nan(size(x, 1), numel(tc));
try
    [y, seg, onset] = bandpass_pieces(x, fs, fmin, fmax, segments, onset_s, S);
catch err
    if strcmp(err.identifier, 'run_pipeline:short'), return; end
    rethrow(err);
end
p = abs(y) .^ 2;
t0 = tc - (L - 1) / 2 / fs;                            % time of each window's first sample
len = seg(:, 2) - seg(:, 1) + 1;
for k = 1:size(seg, 1)
    in = t0 >= onset(k) - 1e-9 & t0 + (L - 1) / fs <= onset(k) + (len(k) - 1) / fs + 1e-9;
    if ~any(in), continue; end
    first = seg(k, 1) + round((t0(in) - onset(k)) * fs);
    m(:, in) = win_mean(p, first, L);
end
end
