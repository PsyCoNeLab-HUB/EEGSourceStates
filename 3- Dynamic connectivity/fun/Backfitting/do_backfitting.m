function [corr_tw, max_tw, ind_tw, cmat_allstr] = do_backfitting(opt, cmat_list, n_subs)
%DO_BACKFITTING Assign every window of every subject to its most similar state.
%   [corr_tw, max_tw, ind_tw, cmat_allstr] = do_backfitting(opt, cmat_list, n_subs)
%   opt.cCAT             number of kept states
%   opt.states_maps_all  nROI x nROI x cCAT state maps
%   opt.conn             cmats{} index (2 = wPLI)
%   opt.method           clustering_method (default modkmeans): the
%                        similarity of the clustering (state_similarity)
%   opt.polarity         without opt.method: 'ignore' (as modkmeans: |r|) or 'signed' (r)
%   Outputs: corr_tw{s} (cCAT x nWindows) similarity,
%   max_tw{s}, ind_tw{s} (label of each window), cmat_allstr{s} (nROI x
%   nROI x nWindows, single).
%   The similarity is the one the clustering uses - for
%   modkmeans the cosine of the lower-triangle edge vectors (no diagonal, no
%   duplicated triangle), |cosine| as polarity is ignored; for
%   kmeans_correlation the correlation - so every window gets the label the
%   clustering would give it (tests/test_stage3.m). corr2 of full
%   matrices (both triangles and the diagonal of ones) would be a
%   different similarity from the clustering's. Vectorised over
%   windows and states.
if ~isfield(opt, 'method')
    opt.method = clustering_method('modkmeans');
    if isfield(opt, 'polarity'), opt.method.polarity = opt.polarity; end
end
nROI = size(opt.states_maps_all, 1);
index = find(tril(true(nROI), -1));
maps = reshape(opt.states_maps_all, nROI * nROI, []);
maps = maps(index, 1:opt.cCAT);
corr_tw = cell(1, n_subs);  max_tw = corr_tw;  ind_tw = corr_tw;  cmat_allstr = corr_tw;
for isub = 1:n_subs
    C = load(cmat_list{isub}, 'cmats');
    connmat = permute(single(C.cmats{opt.conn}), [2, 3, 1]);     % nROI x nROI x nWindows
    cmat_allstr{isub} = connmat;
    X = double(reshape(connmat, nROI * nROI, []));
    corr_tw{isub} = state_similarity(maps, X(index, :), opt.method);   % cCAT x nWindows
    [max_tw{isub}, ind_tw{isub}] = max(corr_tw{isub}, [], 1);
end
end
