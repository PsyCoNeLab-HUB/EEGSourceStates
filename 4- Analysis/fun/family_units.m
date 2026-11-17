function n = family_units(S, T)
%FAMILY_UNITS The comparisons and correlation sets a feature family is tested in, at most.
%   n = family_units(S, T): every comparison of S.comparisons, and every
%   correlation set (S.correlations, and S.covariate_sets on them) with at
%   least one score: a numeric column of the subject table T that matches
%   the set's columns and is not one of its covariates, the ID or the
%   group (set_scales; a measure the run joins to the table, such as the
%   IAF, when the set names it exactly, also before it is joined). Each is
%   a family of the adjustment over families for every
%   feature family (family_adjust), so a run has at most n families per
%   feature family (fewer when a comparison or set has too few recordings
%   for a feature family). T empty (no subject table): the comparisons only.
%   Used before the tests, to state the permutation resolution
%   (resolution_note) in run_statistics and psd_statistics.
n = numel(S.comparisons);
if isempty(T), return; end
sets = {};
for k = 1:numel(S.correlations), sets(end + 1, :) = {S.correlations(k).columns, S.correlations(k).covariates}; end %#ok<AGROW>
for k = 1:numel(S.covariate_sets)
    cs = S.covariate_sets(k);
    b = S.correlations(strcmp({S.correlations.name}, cs.correlations));
    if isempty(b), continue; end
    col = b.columns;
    if isfield(cs, 'columns') && ~isempty(cs.columns), col = cs.columns; end
    sets(end + 1, :) = {col, cs.covariates}; %#ok<AGROW>
end
% the measures the run joins to the table (set_scales: scores when a set
% names one exactly), counted when T does not have them yet
made = strings(0);
if isfield(S, 'iaf_used') && S.iaf_used, made = ["IAF", "IAF_PAF", "IAF_CoG", "IAF_IRASA", "IAF_specparam"]; end
if isfield(S, 'spectral_profile') && S.spectral_profile && ~isempty(which('spectral_profile_measures'))
    made = [made, string(spectral_profile_measures())];
end
for k = 1:size(sets, 1)
    sc = set_scales(T, sets{k, 1}, sets{k, 2}, S);
    p = char(sets{k, 1});
    later = any(arrayfun(@(m) strcmp(p, m) || strcmp(p, "^" + m + "$"), setdiff(made, [string(T.Properties.VariableNames), string(sets{k, 2})])));
    n = n + (any(arrayfun(@(v) isnumeric(T.(v)), sc)) || later);
end
end
