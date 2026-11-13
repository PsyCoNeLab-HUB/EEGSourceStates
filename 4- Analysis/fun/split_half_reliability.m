function [T, H] = split_half_reliability(labels, centre_s, K, conn, block_s)
%SPLIT_HALF_RELIABILITY How reliably the windows of a recording measure it: odd against even blocks.
%   T = split_half_reliability(labels, centre_s, K, conn, block_s)
%   labels    cell, one vector of state labels (1..K) per recording; an empty
%             cell is a recording the run lacks
%   centre_s  cell, the windows' centres in seconds of the recording
%   conn      cell, each window's mean connectivity ({} or empty cells: not used)
%   block_s   block length in seconds (10)
%   Each recording is cut into blocks of block_s by window centre; the
%   windows of odd and of even blocks give two estimates of each measure:
%     coverage, occurrence (entries per minute), duration (mean length of
%     the runs of one state, in windows, runs cut at the block edges): per
%     state
%     mean_conn, sd_conn, cv_conn: of the windows' mean connectivity
%     (state 0)
%   r is their Pearson correlation across recordings, r_sb its
%   Spearman-Brown correction to the whole recording (2r / (1 + r)), the
%   reliability of the measure as stage 4 tests it. The correction assumes
%   two parallel halves of a positive reliability: for r <= 0 (no
%   reliability to correct; 2r / (1 + r) would fall below -1, e.g. -3 for
%   r = -0.6) r_sb is r unchanged. Recordings with fewer
%   than 2 windows in either half, or a measure undefined in one (a state
%   never visited has no duration), are left out of that row (n).
%   H: the two halves' values (recordings x states x 2: coverage,
%   occurrence, duration; recordings x 3 x 2: conn = mean, SD, CV).
%   Why: in real recordings the window labels can agree poorly between
%   settings that find the same maps, while per-recording coverage stays
%   reliable: only recording-level summaries can then be read.
if nargin < 5 || isempty(block_s), block_s = 10; end
if nargin < 4, conn = {}; end
n = numel(labels);
has_conn = ~isempty(conn) && any(~cellfun(@isempty, conn));
cov = nan(n, K, 2);  occ = nan(n, K, 2);  dur = nan(n, K, 2);  C = nan(n, 3, 2);
for s = 1:n
    l = double(labels{s}(:));
    if isempty(l), continue; end
    t = double(centre_s{s}(:));
    if numel(t) ~= numel(l)
        error('split_half_reliability:windows', 'Recording %d: %d labels and %d window centres', s, numel(l), numel(t));
    end
    b = floor(t / block_s);
    half = mod(b, 2);
    step = median(diff(t));                               % window step (s)
    for h = 0:1
        in = half == h;
        if nnz(in) < 2, continue; end
        lh = l(in);  bh = b(in);
        cov(s, :, h + 1) = mean(lh == (1:K), 1);
        starts = [true; lh(2:end) ~= lh(1:end - 1) | bh(2:end) ~= bh(1:end - 1)];   % runs cut at block edges
        run_state = lh(starts);
        run_len = diff([find(starts); numel(lh) + 1]);
        minutes = nnz(in) * step / 60;
        for k = 1:K
            occ(s, k, h + 1) = nnz(run_state == k) / minutes;
            if any(run_state == k), dur(s, k, h + 1) = mean(run_len(run_state == k)); end
        end
        if has_conn && ~isempty(conn{s})
            c = double(conn{s}(:));
            ch = c(in);
            C(s, :, h + 1) = [mean(ch), std(ch), std(ch) / abs(mean(ch))];
        end
    end
end
rows = {};
names = ["coverage", "occurrence", "duration"];
X = {cov, occ, dur};
for m = 1:3
    for k = 1:K
        rows(end + 1, :) = row(names(m), k, X{m}(:, k, 1), X{m}(:, k, 2)); %#ok<AGROW>
    end
end
if has_conn
    cn = ["mean_conn", "sd_conn", "cv_conn"];
    for m = 1:3
        rows(end + 1, :) = row(cn(m), 0, C(:, m, 1), C(:, m, 2)); %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'measure', 'state', 'n', 'r', 'r_sb'});
H = struct('coverage', cov, 'occurrence', occ, 'duration', dur, 'conn', C);
end

function c = row(name, k, a, b)
ok = ~isnan(a) & ~isnan(b);
r = NaN;
if nnz(ok) >= 3 && std(a(ok)) > 0 && std(b(ok)) > 0, r = corr(a(ok), b(ok)); end
r_sb = r;
if r > 0, r_sb = 2 * r / (1 + r); end               % Spearman-Brown only for a positive r
c = {name, k, nnz(ok), r, r_sb};
end
