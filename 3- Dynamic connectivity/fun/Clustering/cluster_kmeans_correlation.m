function R = cluster_kmeans_correlation(X, K, opts)
%CLUSTER_KMEANS_CORRELATION k-means with correlation distance for K states (clustering_method 'kmeans_correlation').
%   R = cluster_kmeans_correlation(X, K, opts): the windows (columns of X)
%   clustered with distance 1 - Pearson correlation: every window and every
%   centroid is centred and normalised, so a state is a pattern of edges
%   above and below the window's mean, with its sign. k-means++ starts
%   (Arthur & Vassilvitskii 2007: probability proportional to the distance
%   to the nearest centre),
%   opts.reps restarts, at most opts.max_iterations iterations; the restart
%   with the smallest total distance is kept; a state left without windows
%   restarts from the window farthest from its state's new centroid, which
%   leaves its state (as kmeans' 'EmptyAction' 'singleton'; when that state
%   has no other window, the first window of the first state with several).
%   Polarity: 'signed'.
%   The iterations are Lloyd's (Lloyd 1982) with the correlation distance:
%   each window goes to the centroid it correlates with most, and each
%   centroid is the mean of its centred, unit-norm windows, centred and
%   normalised again: MATLAB's kmeans with 'Distance' 'correlation'. (With
%   Lloyd's squared Euclidean distance to the plain mean, a centroid's norm
%   would count too, and some windows could go to another state.) Unlike the modified k-means of microstate
%   analysis ('modkmeans': Pascual-Marqui et al. 1995), which does not
%   centre the windows and ignores the sign, a state here is centred and
%   signed: a window anticorrelated with it is far from it. k-means on
%   windowed connectivity: Allen et al. 2014 and Damaraju et al. 2014
%   (fMRI), Allen et al. 2018 and Williams et al. 2018 (EEG);
%   docs/references.md.
%   opts.engine 'fast' (default): Lloyd's iterations as MATLAB's kmeans
%   runs them (batch phase), with the assignments and the centroids each
%   one matrix product of all the windows (multithreaded): the same labels
%   as kmeans from the same starts (test_stage3), many times faster;
%   'toolbox': MATLAB's kmeans itself ('Distance', 'correlation',
%   'Start', 'plus', 'OnlinePhase', 'off'), which reads the windows once per
%   state at every iteration. opts.start (window indices) replaces the
%   k-means++ starts (tests).
%   Stops (stage3:constant_windows) when a window has the same value on
%   every edge, rounding aside (its centred norm at most sqrt(eps) of its
%   norm): its correlation with any state is undefined. MATLAB's kmeans
%   stops on constant windows too, but its criterion (a centred norm at
%   most eps of the largest window's) lets most exactly constant windows
%   of thousands of edges through, by the rounding of their mean.
%   Returns, as modkmeans for one K: A_all{1} (centred, unit-norm maps),
%   L_all{1}, Z_all{1} (correlation of every window with every map), R2
%   (mean squared correlation of the windows with their state's map: the
%   share of their centred variance it explains); MSE and the modkmeans
%   residuals are NaN.
Xs = X - mean(X, 1);
c = vecnorm(Xs, 2, 1);
flat = c <= sqrt(eps) * vecnorm(X, 2, 1);        % constant windows, rounding aside
if any(flat)
    error('stage3:constant_windows', ['%d windows have the same value on every edge (first: %s): ' ...
        'their correlation with any state is undefined'], nnz(flat), mat2str(find(flat, 5)));
end
Xs = Xs ./ c;                                    % centred, unit-norm windows
if isfield(opts, 'engine') && strcmp(opts.engine, 'toolbox')
    [idx, C] = kmeans(X', K, 'Distance', 'correlation', 'Replicates', opts.reps, 'Start', 'plus', ...
        'MaxIter', opts.max_iterations, 'EmptyAction', 'singleton', 'OnlinePhase', 'off', 'Display', 'off');
    L = idx(:)';
    A = C' - mean(C', 1);
else
    best = inf;
    for r = 1:opts.reps
        if isfield(opts, 'start')               % given starting windows (tests)
            C0 = Xs(:, opts.start);
        else
            C0 = plusplus(Xs, K);
        end
        [Lr, Ar, d] = lloyd(Xs, C0, opts.max_iterations);
        if d < best
            best = d;  L = Lr;  A = Ar;
        end
    end
end
A = A ./ vecnorm(A, 2, 1);
Z = A' * Xs;                                     % K x windows: correlations
z = Z(L + K * (0:numel(L) - 1));
R = struct('A_all', {{A}}, 'L_all', {{L}}, 'Z_all', {{Z}}, 'R2', mean(z .^ 2), 'MSE', NaN, ...
    'sig2_modk', NaN, 'sig2_modk_mcv', NaN, 'K_act', K, 'opts', opts);
end

function C = plusplus(Xs, K)
% k-means++ starts with the correlation distance (1 - r), as MATLAB's kmeans
N = size(Xs, 2);
C = zeros(size(Xs, 1), K);
C(:, 1) = Xs(:, randi(N));
d = max(1 - C(:, 1)' * Xs, 0);
for j = 2:K
    if sum(d) == 0
        C(:, j) = Xs(:, randi(N));
    else
        C(:, j) = Xs(:, find(rand * sum(d) <= cumsum(d), 1));
    end
    d = min(d, max(1 - C(:, j)' * Xs, 0));
end
end

function [L, C, total] = lloyd(Xs, C, max_iter)
% batch k-means with correlation distance: assign every window to its most
% correlated centroid, then each centroid = centred, normalised mean of its
% windows; until no window moves (ties keep their state) or max_iter
[~, N] = size(Xs);
K = size(C, 2);
S = C' * Xs;
[s, L] = max(S, [], 1);
for it = 1:max_iter
    W = zeros(N, K);
    W(L * N - N + (1:N)) = 1;
    Csum = Xs * W;                                % sum of each state's windows
    cnt = sum(W, 1);
    if any(cnt == 0)                              % empty states: as kmeans' 'EmptyAction' 'singleton'
        C = Csum - mean(Csum, 1);
        Sn = (C ./ vecnorm(C, 2, 1))' * Xs;       % the new centroids (NaN rows: the empty states)
        d = 1 - Sn(L + K * (0:N - 1));            % each window's distance to its state's new centroid
        clear Sn
        for j = find(cnt == 0)
            [~, far] = max(d);                    % the farthest window moves to the empty state
            from = L(far);
            if cnt(from) < 2                      % its state would empty: the first window of the first state with others
                from = find(cnt > 1, 1);
                far = find(L == from, 1);
            end
            Csum(:, from) = Csum(:, from) - Xs(:, far);   % out of its state
            Csum(:, j) = Xs(:, far);
            cnt(from) = cnt(from) - 1;  cnt(j) = 1;
            L(far) = j;
            d(far) = 0;
            c = Csum(:, from) - mean(Csum(:, from));      % the distances to its state's new centroid
            r = (c / norm(c))' * Xs;
            in = L == from;
            d(in) = 1 - r(in);
        end
    end
    C = Csum - mean(Csum, 1);
    C = C ./ vecnorm(C, 2, 1);
    S = C' * Xs;
    [snew, Lnew] = max(S, [], 1);
    stay = S(L + K * (0:N - 1)) >= snew;          % ties: no move
    Lnew(stay) = L(stay);
    snew(stay) = S(L(stay) + K * (find(stay) - 1));
    if isequal(Lnew, L), s = snew; break; end
    L = Lnew;
    s = snew;
end
total = sum(1 - s);
end
