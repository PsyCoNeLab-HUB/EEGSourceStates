function X = window_matrix(cmat_all, sub_trials, subs)
%WINDOW_MATRIX The windows as the clustering sees them: edges x windows, each of unit norm.
%   X = window_matrix(cmat_all, sub_trials, subs)
%   cmat_all    windows x edges (load_and_concatenate), recordings one after the other
%   sub_trials  number of windows of each recording
%   subs        name of each recording (for the error messages)
%   The windows in the form modkmeans takes them (edges x windows),
%   scaled to unit norm so that every window weighs the same in the maps
%   (modkmeans' labels do not depend on the scale). They are NOT centred:
%   modkmeans ignores polarity (it was written for EEG topographies), and
%   centred connectivity patterns put a pattern and its opposite in the same
%   state (a large share of the windows); uncentred
%   wPLI windows all point the same way, and the states equal those of a
%   signed k-means.
%   Stops, naming the recordings, when a window has a NaN or Inf value or is
%   zero on every edge (it has no direction: every restart's fit would be NaN).
%   In fun/Clustering so that its code is in the clustering's cache key.
X = double(cmat_all');
bad = any(~isfinite(X), 1);
if any(bad)
    error('stage3:nonfinite', '%d windows with NaN or Inf values, in %s: check these recordings (stage 1)', ...
        nnz(bad), recordings(bad, sub_trials, subs));
end
n = vecnorm(X, 2, 1);
if any(n == 0)
    error('stage3:zero_windows', ['%d windows are zero on every edge, in %s: they have no pattern to cluster; ' ...
        'check these recordings (stage 1: a flat stretch not cut?)'], nnz(n == 0), recordings(n == 0, sub_trials, subs));
end
X = X ./ n;
end

function s = recordings(bad_w, sub_trials, subs)
stop_w = cumsum(sub_trials(:));
idx = find(bad_w);
bad_s = unique(arrayfun(@(w) find(stop_w >= w, 1), idx));
s = strjoin(string(subs(bad_s)), ', ');
end
