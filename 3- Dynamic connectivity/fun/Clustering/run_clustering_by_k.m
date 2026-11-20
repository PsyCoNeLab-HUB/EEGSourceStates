function Res = run_clustering_by_k(X, NCs, method, opts, seed, parallel, max_workers)
%RUN_CLUSTERING_BY_K The clustering method for each number of states, seeded, optionally in parallel.
%   Res = run_clustering_by_k(X, NCs, method, opts, seed, parallel, max_workers)
%   X       edges x windows, each window scaled to unit norm
%   NCs     numbers of states
%   method  clustering_method struct (its fit function and properties)
%   opts    reps, max_iterations, engine: passed to method.fit
%   Runs method.fit once per K with rng(seed + K), so the result is the
%   same serial or parallel, and assembles the Res structure modkmeans
%   returns for a range of K (A_all, L_all, Z_all, R2, MSE, sig2_modk,
%   sig2_modk_mcv). The numbers of states run on parallel workers only for
%   methods that gain from it (method.parallel: modkmeans itself, whose
%   workers each hold about five copies of the windows, as many as the
%   memory allows); the others run in this MATLAB, whose matrix products
%   use every core (modkmeans_fast runs as fast serially as on parallel
%   workers).
if nargin < 7, max_workers = 8; end
nK = numel(NCs);
parts = cell(nK, 1);
per_worker = 5 * numel(X) * 8;
mem = available_memory();
by_memory = inf;
if ~isnan(mem), by_memory = max(1, floor(0.7 * mem / per_worker)); end
n_workers = min([nK, max_workers, by_memory]);
if parallel && method.parallel && n_workers > 1 && ~isempty(ver('parallel'))
    pool = gcp('nocreate');
    if isempty(pool)
        pool = parpool('Processes', n_workers);       % one worker per number of states
    end
    fit = method.fit;
    parfor (i = 1:nK, min(n_workers, pool.NumWorkers))
        parts{i} = one_k(fit, X, NCs(i), opts, seed);
    end
else
    for i = 1:nK
        parts{i} = one_k(method.fit, X, NCs(i), opts, seed);
    end
end
Res.A_all = cellfun(@(p) p.A_all{1}, parts, 'UniformOutput', false);
Res.L_all = cellfun(@(p) p.L_all{1}, parts, 'UniformOutput', false);
Res.Z_all = cellfun(@(p) p.Z_all{1}, parts, 'UniformOutput', false);
Res.R2 = cellfun(@(p) p.R2, parts);
Res.MSE = cellfun(@(p) p.MSE, parts);
Res.sig2_modk = cellfun(@(p) p.sig2_modk, parts);
Res.sig2_modk_mcv = cellfun(@(p) p.sig2_modk_mcv, parts);
Res.opts = parts{1}.opts;
Res.method = method.name;
Res.seeds = seed + NCs;
end

function R = one_k(fit, X, K, opts, seed)
old = rng(seed + K, 'twister');                      % the caller's generator is restored after
c = onCleanup(@() rng(old));
R = fit(X, K, opts);
end
