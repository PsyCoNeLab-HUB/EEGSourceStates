function [G, C] = surrogate_variability(S, inv, band, tag)
%SURROGATE_VARIABILITY Window-to-window variability of connectivity against stationary surrogates (stage 4 family 'surrogate_variability').
%   [G, C] = surrogate_variability(S, inv, band, tag) asks how much of each
%   recording's window-to-window variability of connectivity is more than
%   its spectra imply. Short windows give noisy estimates: a recording
%   whose coupling never changes still has a mean connectivity that varies
%   from window to window, and the more so the weaker or narrower its
%   rhythm. The SD of the windows' mean connectivity (sd_conn, cv_conn of
%   the family state_free) mixes the two.
%   Each recording's region time series (stage 1, S.save_scouts) is
%   phase-randomised piece by piece with the SAME random phases for every
%   region (multivariate surrogate, Prichard & Theiler 1994;
%   phase_randomise, as the state null test): every spectrum and
%   cross-spectrum, hence the static coupling, lagged or not, is kept and
%   any change over time is removed. Band-pass, windows and measure as
%   stage 1 (window_mean_connectivity, the recording's own band edges, so
%   IAF-anchored bands too; the windows must be stage 1's), in
%   S.surrogate_variability_n surrogates (5 by default; their mean SD
%   below). Per recording (surrogate_variability.csv):
%     mean_conn, sd_conn, cv_conn   the windows' mean connectivity of
%                  S.state_conn (stage 1's cmats): mean, SD and SD / |mean|
%     mean_conn_surrogate, sd_conn_surrogate, cv_conn_surrogate
%                  the same in the surrogates: the sampling variability the
%                  recording's spectra and static coupling imply
%     sd_ratio     sd_conn / sd_conn_surrogate: 1 = no more variable than a
%                  stationary process with the same spectra
%   Tested as one family (permu_ttest_permu_corr_BNS), with S.covariates:
%     sd_conn      with sd_conn_surrogate as a further covariate
%     cv_conn      with cv_conn_surrogate as a further covariate
%     sd_ratio, sd_conn_surrogate
%   The surrogate enters as a covariate (or the ratio), never subtracted
%   before the test. Seeds: stream S.seed + 2000, substream =
%   the recording's number. Why: with short windows much of the variance
%   of the windows' mean connectivity can be sampling, so a group
%   difference in its SD can be in part what the groups' spectra imply;
%   the surrogates separate the two.
[subs, ids, ~, files] = stage1_outputs(S, inv, band);
n = numel(files);
tag_ma = [file_tag(S.montages{1}) '_' file_tag(S.atlases{1})];
scouts = fullfile(S.results, 'Connectivity', 'Scouts time-series', subs, ['Scouts_' inv '_' tag_ma '.mat']);
miss = ~cellfun(@isfile, scouts);
if any(miss)
    error('surrogate_variability:scouts', ['No region time series for %d recording(s) (%s ...): the surrogates need ' ...
        'S.save_scouts = true in stage 1'], nnz(miss), strjoin(subs(find(miss, 3)), ', '));
end
co = S.co;
ns = S.surrogate_variability_n;
seed = S.seed + 2000;
R = cell(n, 1);
nw = 0;
if S.parallel && ~isempty(ver('parallel')) && n > 8, nw = S.max_workers; end
if nw > 0 && isempty(gcp('nocreate')), parpool('Processes', min(nw, n)); end   % S.max_workers, not the default pool size
parfor (s = 1:n, nw)
    R{s} = one_recording(files{s}, scouts{s}, S, co, ns, seed, s);
end
R = [R{:}];
P = table(string(ids(:)), [R.n_windows]', 'VariableNames', {'id', 'n_windows'});
for f = ["mean_conn", "sd_conn", "cv_conn", "mean_conn_surrogate", "sd_conn_surrogate", "cv_conn_surrogate"]
    P.(f) = [R.(f)]';
end
P.sd_ratio = P.sd_conn ./ P.sd_conn_surrogate;
out = fullfile(bns_run_dir(S), 'Analysis', 'Statistical analysis', tag);
if ~isfolder(out), mkdir(out); end
writetable(P, fullfile(out, 'surrogate_variability.csv'));
fprintf(['Window-to-window SD of mean %s, %d recordings, %d surrogate(s) each: real %.4f, surrogate %.4f, ' ...
    'ratio %.2f (IQR %.2f to %.2f; medians)\n'], S.conn{co}, n, ns, median(P.sd_conn), median(P.sd_conn_surrogate), ...
    median(P.sd_ratio), prctile(P.sd_ratio, 25), prctile(P.sd_ratio, 75));
f = ["sd_conn", "cv_conn", "sd_ratio", "sd_conn_surrogate"];
cov = ["sd_conn_surrogate", "cv_conn_surrogate", "", ""];   % feature-specific covariates
nf = numel(f);
cv = nan(n, nf);
for k = find(cov ~= ""), cv(:, k) = P.(cov(k)); end
F = table(repmat(P.id, nf, 1), repelem(f(:), n, 1), zeros(n * nf, 1), reshape(P{:, f}, [], 1), ...
    cv(:), repelem(cov(:), n, 1), 'VariableNames', {'id', 'feature', 'state', 'value', 'covariate', 'covariate_name'});
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'surrogate_variability', out);
end

function r = one_recording(cmats_file, scouts_file, S, co, ns, seed, s)
M = load(cmats_file, 'cmats', 'info');
Sc = load(scouts_file, 'src_data', 'srate', 'segments', 'onset_s');
A = double(M.cmats{co});
[nw, nr, ~] = size(A);
A = reshape(A, nw, nr * nr);
x = mean(A(:, tril(true(nr), -1)), 2);                % the real windows (stage 1)
first = double(M.info.windows{co}.first_sample(:));
rs = RandStream('mrg32k3a', 'Seed', seed);
rs.Substream = s;
Sb = S;  Sb.band_ref = [];                            % anchored: the windows and filter of stage 1
if isfield(M.info, 'band_ref'), Sb.band_ref = M.info.band_ref; end
X = double(Sc.src_data);
st = zeros(3, ns);                                     % mean, SD, CV of each surrogate
for j = 1:ns
    Y = X;
    for k = 1:size(Sc.segments, 1)
        idx = Sc.segments(k, 1):Sc.segments(k, 2);
        Y(:, idx) = phase_randomise(X(:, idx), rs);
    end
    [m, f, seg] = window_mean_connectivity(Y, Sc.srate, M.info.band_hz, Sc.segments, Sc.onset_s, Sb);
    if ~isequal(seg, M.info.segments) || ~isequal(double(f), first)
        error('surrogate_variability:windows', '%s: the surrogate''s windows differ from stage 1''s', cmats_file);
    end
    st(:, j) = [mean(m); std(m); std(m) / abs(mean(m))];
end
st = mean(st, 2);
r = struct('n_windows', nw, 'mean_conn', mean(x), 'sd_conn', std(x), 'cv_conn', std(x) / abs(mean(x)), ...
    'mean_conn_surrogate', st(1), 'sd_conn_surrogate', st(2), 'cv_conn_surrogate', st(3));
end
