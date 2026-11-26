function T = state_checks(S, results, NCs, rule, tag)
%STATE_CHECKS Whether the states of one band are worth reading: stage 3's checks in one row.
%   T = state_checks(S, results, NCs, rule, tag): one row, which stage 3
%   writes to Results/states_checks_<tag>.csv and keeps in CAT_IC_dyn
%   (results.checks), and which stage 4 copies into summary.csv and
%   families.csv (column states_checks) for the families of the states
%   (microfeatures, GT, sequence, language): their tests are run and
%   adjusted whatever the checks say, and the column says what to read
%   them with. NCs: the numbers of states tried (S.NCs); rule: how k was
%   chosen. Columns:
%     k, k_rule                the number of states analysed, and how
%     k_at_grid_max            k is the largest of NCs and was chosen by the
%                              rule (not S.k_fixed): a larger k might be as
%                              stable (warning stage3:k_max)
%     stability, best_stability, stable
%                              split-half ARI at k, the best over NCs, and
%                              best >= 0.6 (NaN, missing: not computed;
%                              warning stage3:unstable, stage 3)
%     null_p, null_relative_excess, above_surrogates
%                              the surrogate test of the states (S.null_test):
%                              above when p <= max(0.05, 1/(n + 1)), i.e. the
%                              real mean fit above every surrogate with fewer
%                              than 19 (warning stage3:null)
%     clusters, continuum_margin
%                              the continuum test: the gain at k above every
%                              null; the smallest real gain - null maximum
%                              (warning stage3:continuum, stage 3)
%     recording_V              Cramer's V of recording x state over all
%                              windows (raw labels; chi-square of crosstab):
%                              0 when every recording has the same share of
%                              each state, 1 when each recording sits in one
%                              state. V^2 is the share of the labels'
%                              variance that the recording explains (for two
%                              states exactly). Short recordings raise it
%                              (their shares vary by chance)
%     recordings_one_state     share of the recordings with 90% or more of
%                              their windows in one state
%     follows_recordings       recording_V >= 0.5 or recordings_one_state >=
%                              0.25: the states separate recordings more
%                              than moments, and coverage then measures a
%                              static difference (warning stage3:recordings)
%     anticorrelated_windows   share of the windows anti-correlated with their
%                              state's map (methods that ignore polarity)
%     anticorrelated_max_state the largest share in one state
%                              (results.anticorrelated_by_state: each state's)
%     failed                   the checks that failed, "" when none (checks
%                              that were not run do not count)
k = results.evalCrit.optClu;
T = table(string(tag), k, string(rule), 'VariableNames', {'tag', 'k', 'k_rule'});
T.k_at_grid_max = numel(NCs) > 1 && k == max(NCs) && isempty(S.k_fixed);
T.stability = NaN;  T.best_stability = NaN;  T.stable = string(missing);
St = [];
if isfield(results.evalCrit, 'stability'), St = results.evalCrit.stability; end
if istable(St) && height(St)
    T.stability = St.stability(St.K == k);
    T.best_stability = max(St.stability);
    T.stable = string(T.best_stability >= 0.6);
end
T.null_p = NaN;  T.null_relative_excess = NaN;  T.above_surrogates = string(missing);
N = results.null_test;
if istable(N) && height(N)
    r = N(N.role == "test", :);
    T.null_p = r.p(1);
    T.null_relative_excess = r.relative_excess(1);
    T.above_surrogates = string(r.p(1) <= max(0.05, 1 / (r.n_surrogates(1) + 1)));
end
T.clusters = string(missing);  T.continuum_margin = NaN;
C = results.continuum_test;
if istable(C) && height(C)
    g = C(C.k == k & C.measure == "gain", :);
    if height(g)
        T.continuum_margin = min(g.real - g.null_max);
        T.clusters = string(T.continuum_margin > 0);
    end
end
[T.recording_V, T.recordings_one_state] = recording_dependence(results.labels, results.sub_trials);
T.follows_recordings = T.recording_V >= 0.5 || T.recordings_one_state >= 0.25;
T.anticorrelated_windows = results.anticorrelated_windows;
T.anticorrelated_max_state = NaN;
if isfield(results, 'anticorrelated_by_state') && any(isfinite(results.anticorrelated_by_state))
    T.anticorrelated_max_state = max(results.anticorrelated_by_state);
end
failed = strings(0, 1);
if T.stable == "false", failed(end + 1) = "unstable"; end
if T.above_surrogates == "false", failed(end + 1) = "not above surrogates"; end
if T.clusters == "false", failed(end + 1) = "continuum"; end
if T.k_at_grid_max, failed(end + 1) = "k at the largest of S.NCs"; end
if T.follows_recordings, failed(end + 1) = "states follow the recordings"; end
T.failed = strjoin(failed, "; ");
% the warnings of the checks stage 3 does not warn about itself
if T.above_surrogates == "false"
    r = N(N.role == "test", :);
    warning('stage3:null', ['%s: the states are not more than stationary connectivity gives: at k = %d the ' ...
        'windows'' mean fit %.4f does not exceed that of %d phase-randomised surrogates (mean %.4f, p = %.2f). ' ...
        'The states may be noise around one pattern; read the state-free features (stage 4, S.state_free) ' ...
        'first. Stage 4 tests their families anyway: states_checks in summary.csv and families.csv says so'], ...
        tag, k, r.real(1), r.n_surrogates(1), r.surrogate_mean(1), r.p(1));
end
if T.k_at_grid_max
    warning('stage3:k_max', ['%s: k = %d is the largest number of states tried (S.NCs = %s), chosen by %s: ' ...
        'a larger k may be as reproducible (with many windows the split-half stability of any k with a ' ...
        'unique solution approaches 1, and the rule takes the largest k within 0.02 of the best). Add ' ...
        'larger numbers to S.NCs, or read k as a lower bound'], tag, k, mat2str(NCs), rule);
end
if T.follows_recordings
    warning('stage3:recordings', ['%s: the states follow the recordings more than time: Cramer''s V of ' ...
        'recording x state %.2f, %.0f%% of the recordings with 90%% or more of their windows in one state. ' ...
        'Coverage then separates recordings, a static difference, more than moments: compare its effects ' ...
        'with those of the static families before reading them as dynamics'], tag, T.recording_V, ...
        100 * T.recordings_one_state);
end
end

function [V, one_state] = recording_dependence(labels, sub_trials)
% Cramer's V of recording x state (crosstab's chi-square) and the share of
% recordings with 90% or more of their windows in one state
labels = labels(:);
rec = repelem((1:numel(sub_trials))', sub_trials(:));
V = NaN;  one_state = NaN;
if numel(rec) ~= numel(labels) || isempty(labels), return; end
[tbl, chi2] = crosstab(rec, labels);
if min(size(tbl)) > 1
    V = sqrt(chi2 / (numel(labels) * (min(size(tbl)) - 1)));
end
one_state = mean(max(tbl, [], 2) ./ sum(tbl, 2) >= 0.9);
end
