function T = state_reliability(S, inv, band, tag)
%STATE_RELIABILITY Split-half reliability of the recording-level state and state-free measures (stage 4).
%   T = state_reliability(S, inv, band, tag): for the states of stage 3
%   (raw labels) and the windows of S.state_conn, the reliability of each
%   recording's coverage, occurrence and mean duration of every state and of
%   the mean, SD and CV of the windows' mean connectivity, from the odd and
%   even blocks of S.reliability_block seconds of every recording
%   (split_half_reliability: correlation across recordings, Spearman-Brown
%   corrected). Written to Statistical analysis/<tag>/reliability.csv. Not a
%   test: it says which measures a recording's data estimate well enough to
%   compare groups on.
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
centre = cell(numel(files), 1);  conn = cell(numel(files), 1);
nw = 0;
if S.parallel && ~isempty(ver('parallel')) && numel(files) > 8, nw = S.max_workers; end
if nw > 0 && isempty(gcp('nocreate')), parpool('Processes', min(nw, numel(files))); end   % S.max_workers, not the default pool size
parfor (s = 1:numel(files), nw)
    w = load(files{s}, 'cmats', 'info');
    centre{s} = double(w.info.windows{co}.centre_s(:));   % the windows of the analysed measure
    A = double(w.cmats{co});
    nr = size(A, 2);
    A = reshape(A, size(A, 1), nr * nr);
    conn{s} = mean(A(:, tril(true(nr), -1)), 2);
end
for s = 1:numel(files)                                  % a recording the states lack, or with other windows
    if ~isempty(labels{s}) && numel(labels{s}) ~= numel(centre{s}), labels{s} = []; end
end
T = split_half_reliability(labels, centre, K, conn, S.reliability_block);
out = fullfile(bns_run_dir(S), 'Analysis', 'Statistical analysis', tag);
if ~isfolder(out), mkdir(out); end
writetable(T, fullfile(out, 'reliability.csv'));
cv = T.r_sb(T.measure == "coverage");
fprintf('Split-half reliability (blocks of %g s, %d recordings): coverage %.2f (lowest state %.2f), duration %.2f, SD of mean connectivity %.2f\n', ...
    S.reliability_block, nnz(~cellfun(@isempty, labels)), mean(cv), min(cv), ...
    mean(T.r_sb(T.measure == "duration"), 'omitnan'), T.r_sb(T.measure == "sd_conn"));
end
