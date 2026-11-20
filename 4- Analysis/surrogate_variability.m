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
%                  S.state_conn (stage 1's cmats): mean, SD and 100 x SD / |mean|
%                  (percent, as in state_free_features.csv)
%     mean_conn_surrogate, sd_conn_surrogate, cv_conn_surrogate
%                  the same in the surrogates: the sampling variability the
%                  recording's spectra and static coupling imply
%     sd_ratio     sd_conn / sd_conn_surrogate: 1 = no more variable than a
%                  stationary process with the same spectra
%   Tested as one family (permu_ttest_permu_corr_BNS), with S.covariates:
%     sd_conn      with sd_conn_surrogate as a further covariate
%     cv_conn      with cv_conn_surrogate as a further covariate (not for
%                  dwPLI, centred on 0: its mean can be near 0 or change
%                  sign between recordings, as in state_free_features;
%                  kept in the table)
%     sd_ratio, sd_conn_surrogate
%   The surrogate enters as a covariate (or the ratio), never subtracted
%   before the test. Seeds: stream S.seed + 2000, substream from the
%   recording's name (recording_substream: the same whatever the other
%   recordings of the run, so adding or leaving out recordings does not
%   draw the others' surrogates again). Cached per recording, as the
%   spectral profile (results/Connectivity/surrogate_variability/<tag>/
%   <recording>.mat): the values depend only on the recording's stage 1
%   outputs (its stage 1 key), the measure and band edges, the seed and
%   substream, the number of surrogates and this code (with
%   phase_randomise and window_mean_connectivity), so stage 4 run again
%   (other covariates, tests, correlation sets, recordings,
%   S.analysis_name) reads them instead of computing them; the log says
%   how many it computes. Why the
%   surrogates: with short windows much of the variance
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
cache_dir = fullfile(S.results, 'Connectivity', 'surrogate_variability', tag);
if ~isfolder(cache_dir), mkdir(cache_dir); end
cached = fullfile(cache_dir, strcat(subs(:), '.mat'));
code = file_fingerprint(cellfun(@which, {'surrogate_variability', 'phase_randomise', 'window_mean_connectivity'}, ...
    'UniformOutput', false));
keys = cell(n, 1);
todo = true(n, 1);
for s = 1:n
    w = load(files{s}, 'info');
    V = struct('stage1', [w.info.settings_key ':' w.info.input_key], 'conn', S.conn{co}, ...
        'band_hz', w.info.band_hz, 'seed', seed, 'substream', recording_substream(subs{s}), 'n', ns, 'code', code);
    keys{s} = hash_text(jsonencode(V));
    if isfile(cached{s})
        try
            todo(s) = ~strcmp(getfield(load(cached{s}, 'key'), 'key'), keys{s});
        catch                                          % unreadable: computed again
        end
    end
end
fprintf('Surrogate variability: %d recordings, %d to compute\n', n, nnz(todo));
idx = find(todo);
f_todo = files(idx);  sc_todo = scouts(idx);  c_todo = cached(idx);  k_todo = keys(idx);  s_todo = subs(idx);   % sliced
nw = 0;
if S.parallel && ~isempty(ver('parallel')) && numel(idx) > 8, nw = S.max_workers; end
if nw > 0 && isempty(gcp('nocreate')), parpool('Processes', min(nw, numel(idx))); end   % S.max_workers, not the default pool size
parfor (i = 1:numel(idx), nw)
    save_cache(c_todo{i}, one_recording(f_todo{i}, sc_todo{i}, S, co, ns, seed, recording_substream(s_todo{i})), k_todo{i});
end
R = cell(n, 1);
for s = 1:n
    R{s} = getfield(load(cached{s}, 'r'), 'r');
end
R = [R{:}];
P = table(string(ids(:)), [R.n_windows]', 'VariableNames', {'id', 'n_windows'});
for f = ["mean_conn", "sd_conn", "cv_conn", "mean_conn_surrogate", "sd_conn_surrogate", "cv_conn_surrogate"]
    P.(f) = [R.(f)]';
end
P.cv_conn = 100 * P.cv_conn;                          % percent, as cv_conn of state_free_features.csv
P.cv_conn_surrogate = 100 * P.cv_conn_surrogate;      % (the cached values are fractions)
P.sd_ratio = P.sd_conn ./ P.sd_conn_surrogate;
out = fullfile(analysis_dir(S), 'Statistical analysis', tag);
if ~isfolder(out), mkdir(out); end
writetable(P, fullfile(out, 'surrogate_variability.csv'));
fprintf(['Window-to-window SD of mean %s, %d recordings, %d surrogate(s) each: real %.4f, surrogate %.4f, ' ...
    'ratio %.2f (IQR %.2f to %.2f; medians)\n'], S.conn{co}, n, ns, median(P.sd_conn), median(P.sd_conn_surrogate), ...
    median(P.sd_ratio), prctile(P.sd_ratio, 25), prctile(P.sd_ratio, 75));
f = ["sd_conn", "cv_conn", "sd_ratio", "sd_conn_surrogate"];
cov = ["sd_conn_surrogate", "cv_conn_surrogate", "", ""];   % feature-specific covariates
if strcmpi(S.conn{co}, 'dwpli')                       % centred on 0: its CV is not tested
    fprintf('Not tested (in the table only): cv_conn, cv_conn_surrogate\n');
    f(2) = [];  cov(2) = [];
end
nf = numel(f);
cv = nan(n, nf);
for k = find(cov ~= ""), cv(:, k) = P.(cov(k)); end
F = table(repmat(P.id, nf, 1), repelem(f(:), n, 1), zeros(n * nf, 1), reshape(P{:, f}, [], 1), ...
    cv(:), repelem(cov(:), n, 1), 'VariableNames', {'id', 'feature', 'state', 'value', 'covariate', 'covariate_name'});
[G, C] = permu_ttest_permu_corr_BNS(S, F, 'surrogate_variability', out);
end

function k = recording_substream(name)
% the random substream of a recording, from its name (the stage 1 folder):
% the same whatever the other recordings of the run; 1 to 2^31 - 1, so two
% recordings share one with a chance of about 1 in 2 billion
h = hash_text(['surrogate_variability|' char(name)]);
k = 1 + mod(hex2dec(h(1:8)), 2 ^ 31 - 1);
end

function save_cache(file, r, key)
% r and key saved by name
save(file, 'r', 'key');
end

function r = one_recording(cmats_file, scouts_file, S, co, ns, seed, s)
M = load(cmats_file, 'cmats', 'info');
Sc = check_scouts(scouts_file, M.info, {'src_data', 'srate', 'segments', 'onset_s'});   % of these windows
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
