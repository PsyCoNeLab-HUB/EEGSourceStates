function R = cluster_modkmeans(X, K, opts)
%CLUSTER_MODKMEANS Poulsen's modified k-means for K states (clustering_method 'modkmeans').
%   R = cluster_modkmeans(X, K, opts): X edges x windows (unit norm);
%   opts.reps restarts, opts.max_iterations, opts.engine: 'fast'
%   (modkmeans_fast: the same algorithm and labels without modkmeans'
%   copies of the windows) or 'toolbox' (modkmeans, optimised algorithm,
%   no temporal smoothing, best restart by residual variance). Returns
%   modkmeans' Res for one K.
o = struct('reps', opts.reps, 'max_iterations', opts.max_iterations, 'optimised', 1, 'verbose', 0);
if isfield(opts, 'engine') && strcmp(opts.engine, 'toolbox')
    [~, ~, R] = modkmeans(X, K, o);
else
    R = modkmeans_fast(X, K, o);
end
end
