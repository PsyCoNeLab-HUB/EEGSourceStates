function S = state_similarity(maps, X, method)
%STATE_SIMILARITY Fit of every window to every state map, as the clustering method defines it.
%   S = state_similarity(maps, X, method)
%   maps    edges x K state maps
%   X       edges x windows (any scale)
%   method  clustering_method struct (similarity, polarity); default modkmeans
%   S       K x windows: cosine of the windows with the maps ('cosine'), or
%           of the centred windows with the centred maps ('correlation':
%           Pearson correlation), or the method's own function; absolute
%           values when the method ignores polarity. A window's state is its
%           largest value (backfitting, smoothing, criteria).
if nargin < 3, method = clustering_method('modkmeans'); end
sim = method.similarity;
if isa(sim, 'function_handle')
    S = sim(maps, X);
else
    if strcmp(sim, 'correlation')
        maps = maps - mean(maps, 1);
        X = X - mean(X, 1);
    end
    S = (maps ./ vecnorm(maps, 2, 1))' * (X ./ vecnorm(X, 2, 1));
end
if strcmp(method.polarity, 'ignore'), S = abs(S); end
end
