function M = stage3_memory(S, n_windows, n_edges, subs, inv)
%STAGE3_MEMORY Working memory of stage 3's largest steps, in bytes.
%   M = stage3_memory(S, n_windows, n_edges, subs, inv) for the windows of
%   the recordings SUBS (stage 1 folder names) and the inverse solution INV:
%     M.clustering  the clustering, stability, criteria and backfitting: the
%                   windows in single and double precision, a copy per number
%                   of states in the criteria and the full matrices of the
%                   backfitting, about 4 doubles per window and edge in all
%     M.surrogate   the surrogate test (S.null_test.n_surrogates > 0; else 0):
%                   the real windows in double and single precision, and a
%                   surrogate dataset in double precision with the unit-norm,
%                   centred and transposed copies the criteria take, about 6
%                   doubles per window and edge (measured: 5.9 at its peak),
%                   plus M.signals
%     M.signals     the region signals of every recording, which the
%                   surrogate test reads at once in single precision (their
%                   sizes read from stage 1's files, not the data)
%     M.continuum   the continuum test's copulas (S.continuum_test.n_null > 0;
%                   else 0): edges x edges, 3 copies, and with parallel
%                   workers (S.parallel) one per kind of null on each
%                   worker (at most S.max_workers), which receives them all
%     M.need        max(M.clustering, M.surrogate) + M.continuum
%   Used by compute_modkmeans_states_meta_crit to print the memory needed and
%   to warn when it exceeds the memory free.
per = 8 * n_windows * n_edges;                                   % one double copy of the windows
M = struct('clustering', 4 * per, 'surrogate', 0, 'signals', 0, 'continuum', 0, 'need', 0);
if S.continuum_test.n_null > 0
    kinds = numel(cellstr(S.continuum_test.nulls));
    M.continuum = 3 * 8 * n_edges ^ 2;
    if S.parallel                                                % the copulas sent to every worker
        M.continuum = M.continuum + min(S.max_workers, kinds * S.continuum_test.n_null) * kinds * 8 * n_edges ^ 2;
    end
end
if S.null_test.n_surrogates > 0
    tag_ma = [file_tag(S.montages{1}) '_' file_tag(S.atlases{1})];   % the file names of state_null_test
    for s = 1:numel(subs)
        f = fullfile(S.results, 'Connectivity', 'Scouts time-series', subs{s}, ['Scouts_' inv '_' tag_ma '.mat']);
        v = [];
        if isfile(f), v = whos('-file', f, 'src_data'); end
        if ~isempty(v), M.signals = M.signals + 4 * prod(v.size); end
    end
    M.surrogate = 6 * per + M.signals;
end
M.need = max(M.clustering, M.surrogate) + M.continuum;
end
