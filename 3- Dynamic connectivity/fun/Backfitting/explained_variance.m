function gev = explained_variance(maps, X, lab, method)
%EXPLAINED_VARIANCE Share of the windows' variance that each state explains (GEV).
%   gev = explained_variance(maps, X, lab, method)
%   maps    edges x K state maps
%   X       edges x windows (one recording)
%   lab     the state of each window (1 .. K)
%   method  clustering_method struct (similarity, polarity)
%   gev     1 x K: sum over the windows of state k of |x|^2 sim(x, map_k)^2,
%           over the sum of |x|^2 over all windows; a state without windows
%           explains 0. Similarity and norm are those of the clustering
%           (state_similarity): uncentred cosine and norm for modkmeans, so
%           the GEV is the share of the windows' energy that the states fit;
%           correlation and centred norm (the spatial SD) for
%           kmeans_correlation. The windows are weighted by their energy
%           |x|^2 here (stronger connectivity weighs more, as in the GEV of
%           EEG microstates), whereas the clustering saw unit-norm windows
%           (window_matrix) and maximised the unweighted sum of sim^2. A state
%           is assigned and scored by the same similarity.
X = double(X);
if ~isa(method.similarity, 'function_handle') && strcmp(method.similarity, 'correlation')
    Xn = X - mean(X, 1);
else
    Xn = X;
end
w = sum(Xn .^ 2, 1);                                 % |x|^2 in the clustering's geometry
sim = state_similarity(maps, X, method);             % K x windows
K = size(maps, 2);
gev = zeros(1, K);
den = sum(w);
for k = 1:K
    in = lab(:)' == k;
    gev(k) = sum(w(in) .* sim(k, in) .^ 2) / den;
end
end
