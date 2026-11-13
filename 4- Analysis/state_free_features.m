function [G, C] = state_free_features(S, inv, band, tag)
%STATE_FREE_FEATURES How connectivity varies from window to window, without states (stage 4 family 'state_free').
%   [G, C] = state_free_features(S, inv, band, tag) reads the windows of the
%   measure S.state_conn of every recording (stage 1 cmats, the windows that
%   stage 3 clusters) and describes each recording by:
%     mean_conn, sd_conn, cv_conn   mean, SD and coefficient of variation
%                                   (100 SD / |mean|; not tested for dwPLI,
%                                   centred on 0) over the windows of the
%                                   window's mean connectivity (its edges)
%     ac_conn, ac3s_conn            its autocorrelation at the first lag
%                                   without overlap (0.6 s for 6-cycle alpha
%                                   windows) and at the lag nearest 3 s (not
%                                   tested when the two lags are the same,
%                                   as with AEC's 6 s windows)
%     sd_/cv_clustering, sd_/cv_path_length   the same variability for the
%                                   graph measures of each window
%                                   (gt_window_metrics, as stage 3)
%     gradient scores (with a region table giving MNI centroids,
%     S.network_table): each window's node strengths minus the recording's
%     mean node strengths, projected on three axes over the regions, centred
%     and at unit norm: back to front (y), bottom to top (z), right to left
%     hemisphere. pos_front, pos_up, pos_left: where the recording's mean
%     node strengths sit on the axes (minus the mean over recordings);
%     sd_*, ac_*, ac3s_*: SD and autocorrelations of the window scores
%     principal components of the same change of node strength, pooled over
%     the recordings (uncentred: it is already centred on each recording's
%     mean): sd_pc1-3, ac_pc1-3, ac3s_pc1-3. A component whose loadings all
%     share a sign is turned positive (more strength everywhere); another
%     one is turned to correlate positively with the axis it follows most.
%   Why: when the windows form a continuum, not clusters (stage 3's
%   continuum test), the states divide one cloud, coverage is the place of
%   a recording's windows along it, and these scores measure that place
%   and spread directly, without boundaries. Autocorrelations use only
%   pairs of windows of the same continuous piece.
%   The features are tested as one family (permu_ttest_permu_corr_BNS:
%   group comparisons, correlations) and written to
%   Statistical analysis/<tag>/state_free_features.csv (one row per
%   recording) and state_free_components.csv (loadings of the components,
%   their share of the change of node strength, their correlation with the
%   axes).
[~, ids, ~, files] = stage1_outputs(S, inv, band);
n = numel(files);
R = cell(n, 1);
nw = 0;
if S.parallel && ~isempty(ver('parallel')) && n > 8, nw = S.max_workers; end
if nw > 0 && isempty(gcp('nocreate')), parpool('Processes', min(nw, n)); end   % S.max_workers, not the default pool size
co = S.co;
parfor (s = 1:n, nw)
    R{s} = one_recording(files{s}, co);
end
R = [R{:}];
nodes = load_network_table(S, R(1).roi_labels);
[P, coef, lat, r_axes] = state_free_summary(R, nodes);
P = [table(string(ids(:)), 'VariableNames', {'id'}), P];
roi_labels = R(1).roi_labels;
out = fullfile(analysis_dir(S), 'Statistical analysis', tag);
if ~isfolder(out), mkdir(out); end
writetable(P, fullfile(out, 'state_free_features.csv'));
K = table(string(roi_labels(:)), 'VariableNames', {'region'});
for c = 1:size(coef, 2), K.("pc" + c) = coef(:, c); end
writetable(K, fullfile(out, 'state_free_components.csv'));
fprintf(['State-free features of %d recordings: components 1-%d hold %s%% of the change of node strength ' ...
    '(r with front, up, left: %s); lags %s windows (median autocorrelation of mean connectivity %.2f, %.2f)\n'], ...
    n, size(coef, 2), mat2str(round(100 * lat(1:size(coef, 2))', 1)), mat2str(round(r_axes, 2)), ...
    mat2str([R(1).lag1, R(1).lag3]), median(P.ac_conn, 'omitnan'), median(P.ac3s_conn, 'omitnan'));
% features not tested (kept in the table): the autocorrelation at 3 s when
% that lag is the first one without overlap (AEC's windows of 6 s: ac3s_*
% would repeat ac_*), and the coefficient of variation of a measure centred
% on 0 (dwPLI), whose mean can be near 0 or change sign between recordings
drop = {};
if all([R.lag3] == [R.lag1])
    drop = P.Properties.VariableNames(startsWith(P.Properties.VariableNames, 'ac3s_'));
end
if strcmpi(S.conn{co}, 'dwpli'), drop = [drop, {'cv_conn'}]; end
if ~isempty(drop)
    fprintf('Not tested (in the table only): %s\n', strjoin(drop, ', '));
end
f = setdiff(P.Properties.VariableNames, [{'id'}, drop], 'stable');
F = table(repmat(P.id, numel(f), 1), repelem(string(f(:)), n, 1), zeros(n * numel(f), 1), ...
    reshape(P{:, f}, [], 1), 'VariableNames', {'id', 'feature', 'state', 'value'});
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'state_free', out);
end

function r = one_recording(file, co)
w = load(file, 'cmats', 'info');
A = double(w.cmats{co});                                 % windows x regions x regions
[nw, nr, ~] = size(A);
low = tril(true(nr), -1);
E = reshape(A, nw, nr * nr);
r.conn = mean(E(:, low(:)), 2);
r.strength = sum(A, 3) / (nr - 1);                       % zero diagonal: mean edge of each region
Gm = gt_window_metrics(permute(A, [2 3 1]));
r.clustering = Gm.clustering;  r.path_length = Gm.path_length;
if isfield(w.info, 'windows')                            % the windows of this measure (S.measure_windows)
    win = w.info.windows{co};
else                                                     % stage 1 files with the older fields
    win = w.info.plv_wpli_windows;
    if isfield(w.info, 'aec_windows') && ~isempty(strfind(w.info.conn{co}, 'aec')), win = w.info.aec_windows; end %#ok<STREMP>
end
c = double(win.centre_sample(:));
r.lag1 = max(1, ceil(win.samples / win.step));           % first lag without overlap
r.lag3 = max(r.lag1, round(3 * w.info.srate / win.step));
r.ok1 = contiguous(c, r.lag1, win.step);
r.ok3 = contiguous(c, r.lag3, win.step);
r.roi_labels = w.info.roi_labels;
end

function ok = contiguous(c, lag, step)
% windows w whose window w + lag lies lag steps later (same piece)
ok = false(size(c));
if numel(c) > lag
    ok(1:end - lag) = abs(c(1 + lag:end) - c(1:end - lag) - lag * step) < 0.5;
end
end
