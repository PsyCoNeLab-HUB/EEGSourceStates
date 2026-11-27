function T = k_rule_calibration(scenarios, Ns, seeds, quick)
%K_RULE_CALIBRATION The two rules for the number of states (S.k_rule) on simulated windows at several sample sizes.
%   T = k_rule_calibration() reproduces the table "The number of states:
%   the tolerance rule and the null-excess rule" of docs/validation.md:
%   for each scenario, number of recordings N (16, 40, 120; 400 windows
%   each) and seed, the k chosen by the tolerance rule (S.k_rule =
%   'tolerance': the largest k within 0.02 of the best split-half
%   stability, k_stability over all the windows) and by the null-excess
%   rule (S.k_rule = 'null_excess': the fewest states whose split-half
%   stability in the continuum test's sample exceeds that of every null of
%   both kinds, continuum_test at every k), with the stabilities.
%   T = k_rule_calibration(scenarios, Ns, seeds, quick)
%   scenarios  any of 'three', 'three_noisy', 'five', 'continuum',
%              'gaussian' (default all)
%   Ns         numbers of recordings (default [16 40 120])
%   seeds      (default 1)
%   quick      true: fewer restarts and nulls, for a smoke run only
%              (default false)
%   Windows: 25 regions (300 edges). Each recording's windows are a state
%   pattern ('three', 'three_noisy', 'five': K random patterns, the state
%   of each window drawn at random), a mixture of three patterns with
%   random weights on the simplex ('continuum': no clusters, but a triangle
%   whose corners the Gaussian copula of the nulls does not reproduce) or
%   a Gaussian cloud in the space of three patterns ('gaussian': no
%   clusters, the case the nulls model); plus an elongated component (a
%   random direction, growing along the edges, times a random amplitude
%   per window: a cloud stretched along one direction) and noise (SD 0.3,
%   or 1 for 'three_noisy'); each window at unit norm, as in stage 3.
%   Settings as stage 3 with S.NCs = 3:7, the main stability with 10
%   split-halves x 10 restarts (stage 3: 20 x 50), the continuum test with
%   its defaults (19 nulls of each kind, 20,000 windows, 20 restarts, 10
%   splits x 5 restarts).
%   Needs the toolboxes of setup_toolboxes (run here with pipeline_settings)
%   and the Parallel Computing Toolbox for the workers of the continuum
%   test (S.parallel, up to 6 workers; the same results without it).
%   Random numbers: rng(seed, 'twister') for the windows; the clusterings
%   and the nulls are seeded with the seed (as S.seed in stage 3).
%   Prints one line per scenario, N and seed and returns the table
%   (columns k_tolerance, k_null_excess, beats_any: some k beats the nulls,
%   stability, continuum_stability, null_stability_max, k_beating_nulls,
%   k_gain_above_nulls: the k whose gain over one state exceeds every null,
%   seconds). Run time with the defaults: about 2.5 hours (the continuum
%   test's 38 nulls per row, 6 workers).
if nargin < 1 || isempty(scenarios), scenarios = {'three', 'three_noisy', 'five', 'continuum', 'gaussian'}; end
if nargin < 2 || isempty(Ns), Ns = [16 40 120]; end
if nargin < 3 || isempty(seeds), seeds = 1; end
if nargin < 4, quick = false; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
setup_toolboxes(pipeline_settings());
fun = fullfile(stage_folder(root, 'Dynamic connectivity'), 'fun');
addpath(fun, fullfile(fun, 'Clustering'));
NCs = 3:7;
method = clustering_method('modkmeans');
S = struct('seed', 1, 'parallel', true, 'max_workers', 6);
S.continuum_test = struct('n_null', 19, 'nulls', {{'recording', 'pooled'}}, 'n_windows', 20000, 'reps', 20, ...
    'splits', 10, 'stab_reps', 5);
cfg = struct('NCs', NCs, 'max_iterations', 1000, 'engine', 'fast');
so = struct('reps', 10, 'max_iterations', 1000, 'engine', 'fast');
splits = 10;
if quick
    S.continuum_test.n_null = 3;  S.continuum_test.reps = 3;  S.continuum_test.splits = 3;
    S.continuum_test.stab_reps = 2;  so.reps = 3;  splits = 3;
end
rows = {};
for sc = string(scenarios)
    for N = Ns
        for seed = seeds
            t0 = tic;
            [X, W, rw, grp] = simulate(sc, N, seed);
            St = k_stability(X, rw, grp, NCs, method, so, seed, splits, S.parallel, S.max_workers);
            i_tol = choose_k(St.stability, NCs, 0, [], 0.6);
            S.seed = seed;
            C = continuum_test(S, method, cfg, W, rw, grp, []);
            real = nan(1, numel(NCs));  nmax = real;  beats = false(1, numel(NCs));
            for i = 1:numel(NCs)
                r = C(C.measure == "stability" & C.k == NCs(i), :);
                real(i) = r.real(1);  nmax(i) = max(r.null_max);  beats(i) = all(r.real > r.null_max);
            end
            [i_null, ~, above] = choose_k(St.stability, NCs, 0, [], 0.6, beats);
            g = C(C.measure == "gain", :);
            gain_above = arrayfun(@(k) all(g.real(g.k == k) > g.null_max(g.k == k)), NCs);
            rows(end + 1, :) = {sc, N, seed, NCs(i_tol), NCs(i_null), above, mat2str(St.stability', 3), ...
                mat2str(real, 3), mat2str(nmax, 3), mat2str(NCs(beats)), mat2str(NCs(gain_above)), toc(t0)}; %#ok<AGROW>
            fprintf('%s N=%d seed %d: k tolerance %d, k null_excess %d (above %d); stability %s; continuum %s vs nulls %s (%.0f s)\n', ...
                sc, N, seed, NCs(i_tol), NCs(i_null), above, mat2str(St.stability', 3), mat2str(real, 3), ...
                mat2str(nmax, 3), toc(t0));
        end
    end
end
T = cell2table(rows, 'VariableNames', {'scenario', 'N', 'seed', 'k_tolerance', 'k_null_excess', 'beats_any', ...
    'stability', 'continuum_stability', 'null_stability_max', 'k_beating_nulls', 'k_gain_above_nulls', 'seconds'});
end

function [X, W, rw, grp] = simulate(sc, N, seed)
% windows (edges x windows, unit norm) and their connectivity (windows x edges)
rng(seed, 'twister');
e = 300;  nw = 400;
switch sc
    case {"three", "three_noisy"}, P = randn(e, 3);
    case "five", P = randn(e, 5);
    case {"continuum", "gaussian"}, P = randn(e, 3);
end
noise = 0.3;
if sc == "three_noisy", noise = 1; end
W = zeros(e, N * nw);
for r = 1:N
    if sc == "continuum"
        w = -log(rand(3, nw));  w = w ./ sum(w, 1);         % uniform on the simplex: a continuum
        M = P * w;
    elseif sc == "gaussian"
        M = P * randn(3, nw);                               % a Gaussian cloud: no clusters
    else
        M = P(:, randi(size(P, 2), 1, nw));
    end
    M = M + 0.6 * randn(e, 1) * randn(1, nw) .* ((1:e)' / e) + noise * randn(e, nw);
    W(:, (r - 1) * nw + (1:nw)) = M;
end
X = W ./ vecnorm(W, 2, 1);
W = W';
rw = repmat(nw, N, 1);
grp = repmat([1; 2], ceil(N / 2), 1);
grp = grp(1:N);
end
