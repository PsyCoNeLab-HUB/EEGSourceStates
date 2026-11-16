function M = clustering_method(name, engine)
%CLUSTERING_METHOD How stage 3 groups the windows into states: the methods available.
%   M = clustering_method(S)              the method of the settings (S.clustering)
%   M = clustering_method(name, engine)   by name; engine 'fast' (default) or 'toolbox'
%   M.name
%   M.fit         @(X, K, opts): K states from the windows X (edges x windows,
%                 each scaled to unit norm, not centred); returns, as
%                 modkmeans does for one K: A_all{1} (edges x K maps),
%                 L_all{1} (1 x windows: the state of each window), Z_all{1}
%                 (K x windows: fit of each window to each map), R2, MSE,
%                 sig2_modk, sig2_modk_mcv (NaN where not defined). opts:
%                 reps, max_iterations, engine. The caller seeds the random
%                 numbers before each K (rng(S.seed + K)).
%   M.similarity  how a window is compared with a state map by the k
%                 criteria, the backfitting and the smoothing
%                 (state_similarity): 'cosine' (windows as they are),
%                 'correlation' (windows and maps centred), or a function
%                 @(maps, X) giving K x windows
%   M.polarity    'ignore': a pattern and its opposite are the same state
%                 (EEG microstates); 'signed': they are different states
%   M.parallel    true if the numbers of states may run on parallel workers
%                 (each holds a copy of the windows)
%   M.description
%
%   Methods:
%   'modkmeans'           Poulsen's modified k-means (the
%                         default): maps = first eigenvector of each state's
%                         windows, polarity ignored, cosine similarity
%   'kmeans_correlation'  k-means with correlation distance (k-means++
%                         starts, Arthur & Vassilvitskii 2007; stops on a
%                         window with the same value on every edge):
%                         windows and maps centred, sign kept, so a state is
%                         a pattern of edges above and below the window's
%                         mean
%   S.clustering_engine: 'fast' (default; modkmeans_fast, or the batch
%   k-means of cluster_kmeans_correlation: the same labels as the toolboxes
%   from the same starts, one matrix product per iteration) or 'toolbox'
%   (modkmeans itself, or MATLAB's kmeans)
%
%   Adding a method: write fun/Clustering/cluster_<name>.m returning the
%   fields of M.fit for one K, and add a case below with the rule that gives
%   a window's state from the maps (M.similarity), which the backfitting and
%   the smoothing use. Examples:
%   - a decomposition (ICA, NNMF) gives maps (the components) and
%     activations: the state of a window is its largest activation; give
%     as similarity a function computing the activations of new windows
%     (ICA: the unmixing matrix; NNMF: non-negative least squares);
%   - a hidden Markov model gives the state sequence itself: its similarity
%     is the posterior probability of each state, and the smoothing
%     (S.minTime) can be set to 0;
%   the k criteria (calc_criteria_ignoring_no_members) need hard labels and
%   maps, so they apply to every method; a probabilistic model may prefer
%   its own criterion (free energy, cross-validated likelihood).
if isstruct(name)
    S = name;
    name = S.clustering;
    engine = 'fast';
    if isfield(S, 'clustering_engine'), engine = S.clustering_engine; end
elseif nargin < 2
    engine = 'fast';
end
switch lower(char(name))
    case 'modkmeans'
        M = struct('name', 'modkmeans', 'fit', @cluster_modkmeans, 'similarity', 'cosine', ...
            'polarity', 'ignore', 'parallel', strcmp(engine, 'toolbox'), 'engine', engine, ...
            'description', 'Poulsen''s modified k-means (polarity ignored)');
    case 'kmeans_correlation'
        M = struct('name', 'kmeans_correlation', 'fit', @cluster_kmeans_correlation, ...
            'similarity', 'correlation', 'polarity', 'signed', 'parallel', false, 'engine', engine, ...
            'description', 'k-means, correlation distance (centred, signed)');
    otherwise
        error('clustering_method:unknown', ['Unknown clustering method ''%s'': ''modkmeans'' or ' ...
            '''kmeans_correlation'' (see clustering_method.m to add one)'], name);
end
end
