function T = state_reliability(S, inv, band, tag)
%STATE_RELIABILITY Split-half reliability of the recording-level state and state-free measures (stage 4).
%   T = state_reliability(S, inv, band, tag): for the states of stage 3
%   (raw labels) and the windows of S.state_conn, the reliability of each
%   recording's coverage, occurrence and mean duration of every state and of
%   the mean, SD and CV of the windows' mean connectivity, from the odd and
%   even blocks of every recording (split_half_reliability: correlation
%   across recordings, Spearman-Brown corrected). The blocks last
%   max(S.reliability_block, 3 x the window of S.state_conn) seconds
%   (column block_s), as for the static matrices: a window is put in the
%   half of its centre, so with blocks of 10 s AEC's 6 s windows, or
%   dwPLI's (60 cycles, 11 s in theta), would mostly hold data of both
%   halves and the halves would agree for that reason; with blocks of 3
%   windows at most about a third of the windows reach into the other
%   half. Duration here is the mean run of the raw labels, runs cut at the
%   block edges and incomplete runs counted: the reliability of the
%   duration measured this way, near that of MeanDuration (complete
%   segments) but not the same. Written to Statistical
%   analysis/<tag>/reliability.csv. Not a test: it says which measures a
%   recording's data estimate well enough to compare groups on.
x = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results');
res = x.results;
K = size(res.maps, 3);
[subs, ~, ~, files] = stage1_outputs(S, inv, band);
e = cumsum([0, res.sub_trials(:)']);
labels = cell(numel(files), 1);
for i = 1:numel(res.subjects)
    s = find(strcmp(subs, res.subjects{i}));
    if isscalar(s), labels{s} = double(res.labels(e(i) + 1:e(i + 1))); end
end
co = S.co;
centre = cell(numel(files), 1);  conn = cell(numel(files), 1);  window_s = nan(numel(files), 1);
nw = 0;
if S.parallel && ~isempty(ver('parallel')) && numel(files) > 8, nw = S.max_workers; end
if nw > 0 && isempty(gcp('nocreate')), parpool('Processes', min(nw, numel(files))); end   % S.max_workers, not the default pool size
parfor (s = 1:numel(files), nw)
    w = load(files{s}, 'cmats', 'info');
    centre{s} = double(w.info.windows{co}.centre_s(:));   % the windows of the analysed measure
    window_s(s) = w.info.windows{co}.samples / w.info.srate;
    A = double(w.cmats{co});
    nr = size(A, 2);
    A = reshape(A, size(A, 1), nr * nr);
    conn{s} = mean(A(:, tril(true(nr), -1)), 2);
end
for s = 1:numel(files)                                  % other windows: other stage 1 outputs than the states'
    if ~isempty(labels{s}) && numel(labels{s}) ~= numel(centre{s})
        error('state_reliability:windows', ['%s: %d windows in its stage 1 outputs, %d in the states of %s: ' ...
            'the states were made from other stage 1 outputs (run the states again, ' ...
            'run_full_pipeline(S, ''from'', 3))'], subs{s}, numel(centre{s}), numel(labels{s}), tag);
    end
end
block = max([S.reliability_block; 3 * window_s(~cellfun(@isempty, labels))]);   % at least 3 windows
T = split_half_reliability(labels, centre, K, conn, block);
T.block_s = repmat(block, height(T), 1);
out = fullfile(analysis_dir(S), 'Statistical analysis', tag);
if ~isfolder(out), mkdir(out); end
writetable(T, fullfile(out, 'reliability.csv'));
cv = T.r_sb(T.measure == "coverage");
fprintf('Split-half reliability (blocks of %g s, %d recordings): coverage %.2f (lowest state %.2f), duration %.2f, SD of mean connectivity %.2f\n', ...
    block, nnz(~cellfun(@isempty, labels)), mean(cv), min(cv), ...
    mean(T.r_sb(T.measure == "duration"), 'omitnan'), T.r_sb(T.measure == "sd_conn"));
end
