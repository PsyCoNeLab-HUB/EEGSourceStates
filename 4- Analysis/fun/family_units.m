function n = family_units(S, T)
%FAMILY_UNITS The comparisons and correlation sets a feature family is tested in, at most.
%   n = family_units(S, T): every comparison of S.comparisons, and every
%   correlation set (S.correlations, and S.covariate_sets on them) with at
%   least one score: a numeric column of the subject table T that matches
%   the set's columns and is not one of its covariates, the ID or the
%   group. Each is a family of the adjustment over families for every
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
names_T = string(T.Properties.VariableNames);
for k = 1:size(sets, 1)
    sc = names_T(~cellfun(@isempty, regexp(cellstr(names_T), sets{k, 1}, 'once')));
    sc = setdiff(sc, [string(sets{k, 2}), string(S.id_column), string(S.group_column)]);
    n = n + any(arrayfun(@(v) isnumeric(T.(v)), sc));
end
end
