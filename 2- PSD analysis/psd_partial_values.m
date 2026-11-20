function [x, y, adj] = psd_partial_values(S, T, ids, scale, y, set_name, used)
%PSD_PARTIAL_VALUES A score and a measure as their correlation was tested, for the PSD cluster figures.
%   [x, y, adj] = psd_partial_values(S, T, ids, scale, y, set_name, used)
%   T          the subject table (read_subject_table)
%   ids        the recordings' subject IDs, one per value of y
%   scale      the score, a column of T
%   y          the measure of each recording (e.g. a cluster's mean)
%   set_name   the correlation set or covariate set of the test (a covariate
%              set: the subjects of its correlation set, its covariates)
%   used       the covariates the test used, as its Covariates column gives
%              them ("age, sex=m"; "none"): the set's, less the measure's
%              own and same-quantity covariates and any left out as
%              unusable (permu_ttest_permu_corr_BNS); missing: the set's
%   x is the score, NaN outside the set's subjects (and at 0 with the set's
%   zero_as_missing), as the test reads it. With covariates, x and y are
%   their residuals on an intercept and the test's covariate columns (coded
%   by covariate_matrix on the set's subjects, as the test coded them), on
%   the recordings with every value: their Pearson r is the partial r of
%   the test (with S.correlation_type 'spearman' the test ranks first, so
%   the r drawn is the Pearson one of the same residuals). adj: the note
%   for the axis, ' (adjusted for ...)', ' (no covariate of the set used
%   for this measure)', ' (not adjusted)' when the covariates cannot be
%   coded again, or ''.
y = double(y(:));
[ok, row] = ismember(string(ids(:)), string(T.(S.id_column)));
x = nan(numel(y), 1);
x(ok) = double(T.(char(scale))(row(ok)));
cs = S.correlations([]);
covs = {};
if ~isempty(S.correlations)
    cs = S.correlations(strcmp({S.correlations.name}, char(set_name)));
end
if ~isempty(cs)
    covs = cs(1).covariates;
elseif isfield(S, 'covariate_sets') && ~isempty(S.covariate_sets)
    k = find(strcmp({S.covariate_sets.name}, char(set_name)), 1);
    if ~isempty(k)
        cs = S.correlations(strcmp({S.correlations.name}, S.covariate_sets(k).correlations));
        covs = S.covariate_sets(k).covariates;
    end
end
insub = true(height(T), 1);
if ~isempty(cs)
    insub = select_subjects(T, cs(1).subjects);
    tested = false(numel(y), 1);
    tested(ok) = insub(row(ok));
    x(~tested) = NaN;
    if isfield(cs, 'zero_as_missing') && ~isempty(cs(1).zero_as_missing) && cs(1).zero_as_missing
        x(x == 0) = NaN;                          % as the test reads the score
    end
end
if nargin < 7 || ismissing(string(used))
    used = string(strjoin(cellstr(covs), ', '));
    if used == "", used = "none"; end
end
used = string(used);
adj = '';
if used == "none"
    if ~isempty(covs), adj = ' (no covariate of the set used for this measure)'; end
    return
end
names = cellstr(strtrim(split(used, ",")))';
cat_cov = {};
if isfield(S, 'categorical_covariates'), cat_cov = cellstr(S.categorical_covariates); end
idx = find(ok);                                   % the recordings in the table, and of these the set's
idx = idx(insub(row(idx)));                       % subjects: the rows the test coded its covariates on
try
    [Zc, zc_names] = covariate_matrix(T(row(idx), :), unique(regexprep(names, '=.*$', ''), 'stable'), cat_cov);
catch
    adj = ' (not adjusted)';
    return
end
[found, at] = ismember(names, zc_names);
if ~all(found)
    adj = ' (not adjusted)';
    return
end
Z = nan(numel(y), numel(names));
Z(idx, :) = Zc(:, at);                            % the test's covariate columns
use = ~isnan(x) & ~isnan(y) & all(~isnan(Z), 2);
D = [ones(nnz(use), 1), Z(use, :)];
x(use) = x(use) - D * (D \ x(use));
y(use) = y(use) - D * (D \ y(use));
x(~use) = NaN;
adj = sprintf(' (adjusted for %s)', used);
end
