function M = sequence_measures(segs, K, opts)
%SEQUENCE_MEASURES Markov and information measures of one recording's state sequence.
%   M = sequence_measures(segs, K, opts)
%   segs  cell of vectors of states 1..K: the continuous pieces of one
%         recording, one label per window. A piece of fewer than 2 windows
%         is dropped, and no transition is counted across pieces.
%   K     the number of states
%   opts  (optional) .n_surr      first-order Markov surrogates: the syntax
%                                 test, G0 of memory and nonstationarity,
%                                 the bias of switch entropy and returns (200)
%                    .n_blocks    blocks of the homogeneity test (10)
%                    .word_length symbols of the words of the syntax test (3)
%                    .min_counts  switches per cell of the K^word_length
%                                 table of words the syntax test needs (10)
%                    .min_run     the shortest run the labels can have (1);
%                                 smoothed labels: the smoothing's minTime + 1
%                    .stream      RandStream of the surrogates (default:
%                                 seed 0); the other measures are not random
%
%   Two forms of the sequence (von Wegner et al. 2017): the windows
%   ("continuous", one label per window, self-transitions kept) and the
%   switches ("jump": each run of one state collapsed to one symbol, so
%   only the order of the states counts, not how long each lasts). The
%   G statistics are Kullback's likelihood-ratio tests (Kullback, Kupperman
%   and Ku 1962); each is reported as a bias-corrected effect size per
%   symbol, (G - G0) / (2 n), which is near 0 without the structure and,
%   unlike G or its p, does not grow with the length of the sequence. G0 is
%   G's mean without the structure: for memory and nonstationarity its mean
%   in n_surr first-order Markov surrogates with the sequence's transitions
%   and pieces (the surrogates of the syntax test, von Wegner et al. 2025;
%   windows for nonstationarity), because with few switches the chi-square
%   approximation fails (G - df grew as the switches fell); for
%   irreversibility the degrees of freedom. Degrees of freedom are counted
%   on the transitions observed (a jump sequence has no self-transitions);
%   those of the detailed balance are its cycles (detailed_balance_test).
%
%   Three measures are plug-in estimates whose bias grows as the switches
%   fall: switch_entropy (the entropy of few transitions is too low),
%   return_log2 and dwell_cov_ratio (the CoV of few runs is too low). Each
%   is bias-corrected by the parametric bootstrap (Efron and Tibshirani
%   1994, ch. 10): its mean in n_surr draws of the model fitted to the
%   recording, against the value of that model. For the first two, the
%   first-order switch surrogates (model value: the plug-in itself for the
%   entropy, 0 for the returns); for the dwell ratio, as many runs as the
%   state has, memoryless above the floor with its mean (model value 1).
%   Without it the entropy of a first-order chain of 3 states was 0.966
%   bits with 73 switches and 0.996 with 620 (true 1; SD 0.027 with 73), and
%   the dwell ratio of memoryless runs 0.93 with 10 runs, 0.96 with 25,
%   0.99 with 180 (SD 0.24, 0.17, 0.07).
%
%   Smoothed labels have no run shorter than the smoothing allows
%   (opts.min_run): the dwell reference then starts at that floor, and
%   nonstationarity is not computed, because first-order surrogates, whose
%   runs can be 1 window long, are no null for labels with a floor (on
%   stationary sequences with runs of 6 + a geometric number of windows,
%   (G - G0) / (2 n) was -0.011 to -0.005 and moved with the mean run).
%
%   M fields (NaN when the sequence is too short for the measure, or the
%   test has no degree of freedom):
%     memory          jump, first-order Markov test (H0: the next state
%                     depends on the current one only), (G - G0) / (2 n):
%                     memory of the state before the current one; NaN
%                     without three successive states or without df
%     irreversibility jump, detailed balance (H0: i->j as often as j->i),
%                     (G - df) / (2 n): a preferred direction of the
%                     switches; NaN when the pairs of states seen form no
%                     cycle (df 0: always with 2 states, whose switches
%                     alternate)
%     return_log2     jump, log2 of the observed share of immediate returns
%                     (A->B->A) over the share a first-order chain with the
%                     same transitions predicts, minus its mean in the
%                     surrogates (bias-corrected; 0 for a first-order chain).
%                     NaN without any return
%     switch_entropy  jump, entropy rate H(2) - H(1) in bits: how
%                     unpredictable the next state is; bias-corrected, 2 x
%                     the plug-in minus its mean in the surrogates
%                     (log2(K - 1) for switches to every other state at
%                     random)
%     nonstationarity windows, conditional homogeneity of the transitions
%                     over n_blocks consecutive blocks, (G - G0) / (2 n);
%                     NaN with opts.min_run > 1
%     coverage_entropy windows, entropy of the coverage over log2(K):
%                     1 when every state covers the same time
%     dwell_cov_ratio 1 x K, windows: coefficient of variation of the
%                     state's complete runs (the first and last run of a
%                     piece are cut) over that of a memoryless dwell with
%                     the same mean m above the floor f = opts.min_run (f +
%                     a geometric number of windows): sqrt((m - f) (m - f +
%                     1)) / m, sqrt(1 - 1/m) with f = 1; bias-corrected for
%                     the number of runs. 1 when the dwell times are
%                     memoryless, below 1 more regular
%     syntax_z        jump, words of word_length symbols (word_length - 1
%                     switches): the G of their counts against the
%                     first-order prediction, as a z against n_surr
%                     first-order Markov surrogates (each with its own
%                     fitted chain, von Wegner et al. 2025); needs
%                     min_counts * K^word_length switches (270 with 3 states)
%   and, for the record: n_windows, n_switches (switches: symbols of the
%   jump sequence minus its pieces), n_symbols, the G, df and p of each
%   test (memory_G, memory_df, memory_G0, memory_p, ...: the p of memory
%   and nonstationarity from the surrogates, of irreversibility from
%   chi-square), return_obs, return_exp, return_log2_plugin,
%   switch_entropy_plugin, dwell_cov_ratio_plugin (before the bias
%   correction), syntax_G, syntax_p.
%
%   The definitions follow von Wegner's papers. tests/test_sequence_features.m
%   checks every G and measure against reference values, and the G
%   statistics against von Wegner's eeg_microstates and mstsa. Deliberate
%   differences: the effect sizes of memory and nonstationarity subtract
%   the surrogates' mean G, not df; the detailed balance has the df of its
%   cycles, not of every pair (eeg_microstates, mstsa: K(K-1)/2, which
%   rejected a reversible chain in under 1% of draws at p 0.05 and made the
%   effect size fall with the number of switches); a state that is never
%   entered or never left adds nothing to the degrees of freedom of the
%   Markov test; switch entropy and returns are bias-corrected (the
%   plug-in values are kept, and are those compared
%   with the references); the dwell reference of smoothed labels starts at
%   their floor and their nonstationarity is not computed; and the
%   surrogates use MATLAB's random numbers.
%
%   References: Kullback S, Kupperman M, Ku HH (1962) Tests for contingency
%   tables and Markov chains, Technometrics 4:573-608; Billingsley P (1961)
%   Statistical methods in Markov chains, Ann Math Stat 32:12-40; von Wegner F,
%   Tagliazucchi E, Laufs H (2017) NeuroImage 158:99-111; von Wegner F,
%   Laufs H (2018) Front Neuroinform 12:30; von Wegner F et al. (2025)
%   Comput Biol Med 193:110367; Efron B, Tibshirani RJ (1994) An introduction
%   to the bootstrap, Chapman and Hall/CRC, doi:10.1201/9780429246593.
if nargin < 3, opts = struct(); end
o = struct('n_surr', 200, 'n_blocks', 10, 'word_length', 3, 'min_counts', 10, 'min_run', 1, 'stream', []);
for f = fieldnames(opts)', o.(f{1}) = opts.(f{1}); end
if isempty(o.stream), o.stream = RandStream('mt19937ar', 'Seed', 0); end

segs = segs(:)';
segs = cellfun(@(s) double(s(:)'), segs, 'UniformOutput', false);
segs = segs(cellfun(@numel, segs) >= 2);
jsegs = to_jump(segs);
n_win = sum(cellfun(@numel, segs));
n_jump = sum(cellfun(@numel, jsegs));                % symbols of the jump sequence
n_sw = n_jump - numel(jsegs);                        % switches: each piece's first symbol is none

M = struct('memory', NaN, 'irreversibility', NaN, 'return_log2', NaN, 'switch_entropy', NaN, ...
    'nonstationarity', NaN, 'coverage_entropy', NaN, 'dwell_cov_ratio', nan(1, K), 'syntax_z', NaN, ...
    'n_windows', n_win, 'n_switches', n_sw, 'n_symbols', n_jump, 'dwell_cov_ratio_plugin', nan(1, K), ...
    'memory_G', NaN, 'memory_df', NaN, 'memory_G0', NaN, 'memory_p', NaN, ...
    'irreversibility_G', NaN, 'irreversibility_df', NaN, 'irreversibility_p', NaN, ...
    'nonstationarity_G', NaN, 'nonstationarity_df', NaN, 'nonstationarity_G0', NaN, 'nonstationarity_p', NaN, ...
    'return_obs', NaN, 'return_exp', NaN, 'return_log2_plugin', NaN, 'switch_entropy_plugin', NaN, ...
    'syntax_G', NaN, 'syntax_p', NaN);
if n_win == 0, return; end

%% windows: coverage, dwell times, homogeneity over blocks
c1 = ngram_counts(segs, K, 1);
M.coverage_entropy = entropy_bits(c1) / log2(K);
d = run_lengths(segs, K);
f = o.min_run;                                       % memoryless above the floor: f + geometric
for k = 1:K
    nk = numel(d{k});
    if nk > 1
        m = mean(d{k});
        if m > f
            r = std(d{k}) / sqrt((m - f) * (m - f + 1));    % (std / m) / the memoryless CoV
            M.dwell_cov_ratio_plugin(k) = r;
            q = 1 / (m - f + 1);                             % its bias with nk runs: nk memoryless
            X = f + floor(log(rand(o.stream, nk, o.n_surr)) / log(1 - q));   % runs of the same mean
            mb = mean(X, 1);
            rb = std(X, 0, 1) ./ sqrt(max((mb - f) .* (mb - f + 1), 0));
            M.dwell_cov_ratio(k) = r - (mean(rb(isfinite(rb))) - 1);
        end
    end
end
if o.min_run <= 1                                    % first-order surrogates: no floor to the runs
    [M.nonstationarity_G, M.nonstationarity_df] = homogeneity_test(segs, K, o.n_blocks);
    if ~isnan(M.nonstationarity_G)
        sur = surrogate_markov(segs, K, o.n_surr, o.stream);          % stationary first-order chains
        Gs = cellfun(@(s) homogeneity_test(s, K, o.n_blocks), sur);
        [M.nonstationarity_G0, M.nonstationarity_p] = null_mean_p(M.nonstationarity_G, Gs);
        M.nonstationarity = (M.nonstationarity_G - M.nonstationarity_G0) / (2 * n_win);
    end
end

%% switches: memory, detailed balance, returns, entropy rate, syntax
if n_jump == 0, return; end
C2 = ngram_counts(jsegs, K, 2);
sur = surrogate_markov(jsegs, K, o.n_surr, o.stream);                  % first-order switch chains
[M.memory_G, M.memory_df] = markov1_test(jsegs, K, C2);
if M.memory_df > 0                                   % three successive states, a degree of freedom
    Gs = cellfun(@(s) markov1_test(s, K, ngram_counts(s, K, 2)), sur);
    [M.memory_G0, M.memory_p] = null_mean_p(M.memory_G, Gs);
    M.memory = (M.memory_G - M.memory_G0) / (2 * n_jump);
end
[M.irreversibility_G, M.irreversibility_df] = detailed_balance_test(C2);
if M.irreversibility_df > 0                          % a cycle among the pairs seen
    M.irreversibility_p = chi2_p(M.irreversibility_G, M.irreversibility_df);
    M.irreversibility = (M.irreversibility_G - M.irreversibility_df) / (2 * n_jump);
end

[M.return_log2_plugin, M.return_obs, M.return_exp, M.switch_entropy_plugin] = returns_entropy(jsegs, K);
if ~isnan(M.return_log2_plugin) || ~isnan(M.switch_entropy_plugin)
    R = zeros(numel(sur), 2);
    for i = 1:numel(sur)
        [R(i, 1), ~, ~, R(i, 2)] = returns_entropy(sur{i}, K);
    end
    M.return_log2 = M.return_log2_plugin - mean(R(:, 1), 'omitnan');            % 0 for a first-order chain
    M.switch_entropy = 2 * M.switch_entropy_plugin - mean(R(:, 2), 'omitnan');  % the chain's: the plug-in
end

L = o.word_length;
if n_sw / K ^ L >= o.min_counts
    M.syntax_G = syntax_G(jsegs, K, L);
    Gs = cellfun(@(s) syntax_G(s, K, L), sur);
    sd = std(Gs(~isnan(Gs)));
    M.syntax_z = (M.syntax_G - mean(Gs(~isnan(Gs)))) / max(sd, eps_);
    M.syntax_p = (sum(Gs >= M.syntax_G) + 1) / (numel(Gs) + 1);
end
end

%% local functions
function e = eps_()
e = 1e-12;
end

function j = to_jump(segs)
% runs of one state collapsed to one symbol; pieces of fewer than 2 symbols dropped
j = cellfun(@(s) s([true, diff(s) ~= 0]), segs, 'UniformOutput', false);
j = j(cellfun(@numel, j) >= 2);
end

function C = ngram_counts(segs, K, n)
% C(a1, ..., an): the number of times the states a1, ..., an follow each other within a piece
sz = [repmat(K, 1, n), 1];
sz = sz(1:max(n, 2));
C = zeros(sz);
for i = 1:numel(segs)
    s = segs{i};
    m = numel(s) - n + 1;
    if m < 1, continue; end
    sub = zeros(m, n);
    for t = 1:n, sub(:, t) = s(t:t + m - 1); end
    if n == 1, sub = [sub, ones(m, 1)]; end %#ok<AGROW>
    C = C + accumarray(sub, 1, sz);
end
end

function d = run_lengths(segs, K)
% the lengths (windows) of each state's complete runs: the first and last run of a piece are cut
d = cell(1, K);
for i = 1:numel(segs)
    s = segs{i};
    b = find(diff(s) ~= 0) + 1;
    starts = [1, b];
    ends = [b, numel(s) + 1];
    for r = 2:numel(starts) - 1
        d{s(starts(r))}(end + 1) = ends(r) - starts(r);
    end
end
end

function h = entropy_bits(c)
c = c(c > 0);
if isempty(c), h = NaN; return; end
p = c / sum(c);
h = -sum(p .* log2(p));
end

function p = chi2_p(G, df)
p = NaN;
if ~isnan(G) && df > 0, p = chi2cdf(G, df, 'upper'); end
end

function [G0, p] = null_mean_p(G, Gs)
% the mean of G in the surrogates and the surrogate p, (1 + surrogates at least as large) / (n + 1)
Gs = Gs(~isnan(Gs));
G0 = NaN;  p = NaN;
if isempty(Gs), return; end
G0 = mean(Gs);
p = (sum(Gs >= G) + 1) / (numel(Gs) + 1);
end

function g = g_stat(f, num, den)
% 2 sum f log(num / den), terms with f, num or den 0 left out
m = f > 0 & num > 0 & den > 0;
g = 2 * sum(f(m) .* log(num(m) ./ den(m)));
end

function [G, df] = markov1_test(jsegs, K, C2)
% H0: first-order Markov, P(x(t+1) | x(t), x(t-1)) = P(x(t+1) | x(t)) (Kullback et al. 1962)
F3 = ngram_counts(jsegs, K, 3);
f_ij = sum(F3, 3);                                   % K x K
f_jk = reshape(sum(F3, 1), [1, K, K]);
f_j = reshape(sum(sum(F3, 1), 3), [1, K]);
num = F3 .* reshape(f_j, [1, K, 1]);
den = f_ij .* f_jk;
G = g_stat(F3, num, den);
S = C2 > 0;                                          % the transitions observed
indeg = sum(S, 1);  outdeg = sum(S, 2)';
df = sum(max(indeg - 1, 0) .* max(outdeg - 1, 0));   % 0: nothing to test (no state entered and left two ways)
if sum(F3(:)) <= 0, df = 0; end                      % no three successive states
end

function [r, obs, ex, h] = returns_entropy(jsegs, K)
% plug-in values of a jump sequence: r = log2(obs / ex), obs the share of immediate returns
% (A->B->A) among the words of 3 symbols, ex the share a first-order chain with the sequence's
% transitions predicts (sum over a ~= b of pi(a) T(a,b) T(b,a)); h the entropy rate H(2) - H(1), bits
r = NaN;  obs = NaN;  ex = NaN;  h = NaN;
C3 = ngram_counts(jsegs, K, 3);
n3 = sum(C3(:));
if n3 <= 0, return; end
C2 = ngram_counts(jsegs, K, 2);
rs = sum(C2, 2);
T = C2 ./ max(rs, 1);                                % rows without transitions: 0
p = rs / max(sum(C2(:)), eps_);
off = ~eye(K);
ret = 0;
for a = 1:K
    for b = 1:K
        if a ~= b, ret = ret + C3(a, b, a); end
    end
end
obs = ret / n3;
E = p .* T .* T.';
ex = sum(E(off));
if obs > eps_ && ex > eps_, r = log2(obs / ex); end
h = entropy_bits(C2) - entropy_bits(ngram_counts(jsegs, K, 1));
end

function [G, df] = detailed_balance_test(F)
% H0: reversible, the joint counts F(i,j) = F(j,i) (Kullback et al. 1962, symmetry).
% df: the cycle rank of the pairs seen (pairs - states + connected parts; (K-1)(K-2)/2 with every
% pair), the df of the likelihood-ratio test of reversibility of a Markov chain (Billingsley 1961;
% Kolmogorov's cycle conditions): a sequence enters each state as often as it leaves it (+-1 at its
% ends), so the differences F(i,j) - F(j,i) balance at every state and only the cycles are free.
% The symmetry of a table of independent pairs, K(K-1)/2 (eeg_microstates, mstsa), is
% too many: G - df then falls with the number of switches
K = size(F, 1);
G = 0;  A = false(K);
for i = 1:K
    for j = i + 1:K
        a = F(i, j);  b = F(j, i);  s = a + b;
        if s <= 0, continue; end
        A(i, j) = true;  A(j, i) = true;
        if a > 0, G = G + 2 * a * log(2 * a / s); end
        if b > 0, G = G + 2 * b * log(2 * b / s); end
    end
end
df = nnz(A) / 2 - K + max(conncomp(graph(A)));      % a state without pairs is its own part: -1 + 1
end

function [G, df] = homogeneity_test(segs, K, n_blocks)
% H0: the same transitions in n_blocks consecutive blocks of the windows (Kullback et al. 1962);
% blocks split pieces, and no transition crosses a block edge or a cut
lens = cellfun(@numel, segs);
cum = [0, cumsum(lens)];
edges = linspace(0, cum(end), n_blocks + 1);
blocks = cell(1, n_blocks);
for si = 1:numel(segs)
    a = cum(si);  b = cum(si + 1);
    for r = 1:n_blocks
        lo = floor(max(a, edges(r)) - a);  hi = floor(min(b, edges(r + 1)) - a);   % windows lo+1..hi
        if hi - lo >= 2                                % at least one transition
            blocks{r}{end + 1} = segs{si}(lo + 1:hi);
        end
    end
end
Fs = {};
for r = 1:n_blocks
    if isempty(blocks{r}), continue; end
    Fr = ngram_counts(blocks{r}, K, 2);
    if sum(Fr(:)) > 0, Fs{end + 1} = Fr; end %#ok<AGROW>
end
if numel(Fs) < 2, G = NaN; df = 0; return; end
F = sum(cat(3, Fs{:}), 3);
fi = sum(F, 2);
G = 0;
for r = 1:numel(Fs)
    fir = sum(Fs{r}, 2);
    G = G + g_stat(Fs{r}, Fs{r} .* fi, F .* fir);
end
df = max((numel(Fs) - 1) * sum(max(sum(F > 0, 2) - 1, 0)), 1);
end

function G = syntax_G(segs, K, L)
% G of the counts of words of L symbols against the first-order prediction fitted to the same sequence
c = ngram_counts(segs, K, L);
n = sum(c(:));
if n <= 0, G = NaN; return; end
p = ngram_counts(segs, K, 1);
p = p(:) / max(sum(p), eps_);
T = ngram_counts(segs, K, 2);
rs = sum(T, 2);
T = T ./ max(rs, eps_);
T(rs <= 0, :) = repmat(p', nnz(rs <= 0), 1);
pe = p;                                              % pe(a1, ..., am) = p(a1) T(a1,a2) ... T(a(m-1),am)
for m = 2:L
    pe = pe .* reshape(T, [ones(1, m - 2), K, K]);
end
G = g_stat(c, c, n * pe);
end

function sur = surrogate_markov(segs, K, n_surr, stream)
% first-order Markov surrogates with the sequence's state distribution and transitions, pieces of
% the same lengths; no structure beyond the first order (von Wegner et al. 2025)
p = ngram_counts(segs, K, 1);
p = p(:)' / max(sum(p), eps_);
T = ngram_counts(segs, K, 2);
jump = ~any(diag(T));                                % switches: never the same state twice
for b = find(sum(T, 2) <= 0)'                        % a state never left (only at an end): the coverage
    r = p;
    if jump, r(b) = 0; end
    if sum(r) <= 0, r = double((1:K) ~= b); end
    T(b, :) = r;
end
T = T ./ sum(T, 2);
Tc = cumsum(T, 2);
pc = cumsum(p);
sur = cell(1, n_surr);
for i = 1:n_surr, sur{i} = cell(1, numel(segs)); end
for q = 1:numel(segs)
    Lq = numel(segs{q});
    Y = zeros(n_surr, Lq);
    Y(:, 1) = 1 + sum(pc < rand(stream, n_surr, 1), 2);
    for t = 2:Lq
        Y(:, t) = 1 + sum(Tc(Y(:, t - 1), :) < rand(stream, n_surr, 1), 2);
    end
    Y = min(Y, K);
    for i = 1:n_surr, sur{i}{q} = Y(i, :); end
end
end
