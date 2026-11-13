function Res = modkmeans_fast(X, K, opts)
%MODKMEANS_FAST Poulsen's modified k-means for one number of states, without the large temporaries.
%   Res = modkmeans_fast(X, K, opts) gives the result of
%   [~, ~, Res] = modkmeans(X, K, opts) with the settings of stage 3
%   (opts.optimised = 1, no temporal smoothing, best restart by residual
%   variance 'CV'), from the same random numbers: the same initial windows
%   (randperm(N, K) at each restart), the same updates and stopping rule,
%   and the first restart with the smallest residual variance kept.
%   X: edges x windows; opts: reps, max_iterations, thresh (modkmeans' defaults).
%
%   modkmeans builds, at every iteration, A(:,L).*X and the copies
%   X(:,L==k), each the size of the windows, and
%   X - A*activations at every restart. Here the residual variance comes
%   from the activations A'*X (K x N), which the next iteration needs anyway,
%   the maps from one matrix product (multithreaded), the MSE from the
%   norms, and the labels, activations and MSE are computed once, for the
%   restart kept. Labels and maps equal those of modkmeans up to rounding
%   (test_stage3), several times faster.
if nargin < 3 || isempty(opts), opts = struct(); end
defaults = struct('reps', 10, 'max_iterations', 1000, 'verbose', 1, 'thresh', 1e-6, 'lambda', 5, ...
    'b', 0, 'fitmeas', 'CV', 'optimised', 0);
for f = fieldnames(defaults)'
    if ~isfield(opts, f{1}), opts.(f{1}) = defaults.(f{1}); end
end
if opts.b ~= 0 || ~strcmp(opts.fitmeas, 'CV') || ~opts.optimised
    error('modkmeans_fast:options', ['modkmeans_fast reproduces modkmeans with optimised = 1, b = 0 and ' ...
        'fitmeas ''CV'' only; use modkmeans for other options']);
end
opts.smooth = 0;
[C, N] = size(X);
const1 = sum(sum(X.^2));
cols = K * (0:N - 1);                       % Z(L + cols) is Z(L(n), n)
best_sig2 = inf;
A_best = [];
for r = 1:opts.reps
    A = X(:, randperm(N, K));               % K random windows, scaled as in modkmeans
    nrm = sqrt(sum(A.^2, 2));
    nrm(nrm == 0) = 1;                      % an edge at 0 in all K seeds: left at 0 (not 0/0)
    A = A ./ nrm;
    Z = A' * X;
    sig2_old = 0;
    sig2 = inf;
    it = 0;
    while abs(sig2_old - sig2) >= opts.thresh * sig2 && opts.max_iterations > it
        it = it + 1;
        sig2_old = sig2;
        [~, L] = max(Z.^2, [], 1);
        W = zeros(N, K);                             % each window's activation in its state's column
        W(L * N - N + (1:N)) = Z(L + cols);
        A = X * W;                                   % activation-weighted sum of each state's windows
        nrm = sqrt(sum(A.^2, 1));
        has = nrm > 0;                               % a state without windows keeps a map of zeros
        A(:, has) = A(:, has) ./ nrm(has);
        Z = A' * X;
        sig2 = (const1 - sum(Z(L + cols).^2)) / (N * (C - 1));
    end
    if sig2 < best_sig2
        best_sig2 = sig2;
        A_best = A;
    end
end
% the solution kept, as modkmeans returns it
Z = A_best' * X;                            % not set to zero outside each window's state
[~, L] = max(Z.^2, [], 1);
z = Z(L + cols);
nrmA2 = sum(A_best.^2, 1);
MSE = sum(sum(X.^2, 1) - 2 * z.^2 + z.^2 .* nrmA2(L)) / (C * N);   % mean((X - A*activations).^2)
Res.Z_all = {Z};
Res.A_all = {A_best};
Res.L_all = {L};
Res.R2 = 1 - best_sig2 / (const1 / (N * (C - 1)));
Res.MSE = MSE;
Res.sig2_modk = best_sig2;
Res.sig2_modk_mcv = best_sig2 * ((C - 1)^-1 * (C - 1 - K))^-2;
Res.K_act = K;
Res.opts = opts;
end
