function scales = set_scales(T, pattern, covariates, S)
%SET_SCALES The scores of a correlation set: the columns of the subject table it matches.
%   scales = set_scales(T, pattern, covariates, S): the names (string) of
%   the columns of T that the regular expression PATTERN (the set's
%   columns) matches, without the set's covariates, the ID column and the
%   group column, in the order of T. The measures that the pipeline joins
%   to the table (read_subject_table: the IAF of stage 1 and the measures
%   of the spectral profile; T.Properties.UserData.joined) are scores only
%   when the pattern names one exactly ('IAF' or '^IAF$'): a broad pattern
%   ('.', '^[A-Z]') would otherwise make them scores of the set, and the
%   families counted before the tests (family_units, from the table without
%   them) would miss them. The callers keep the numeric columns.
names = string(T.Properties.VariableNames);
scales = names(~cellfun(@isempty, regexp(cellstr(names), pattern, 'once')));
scales = setdiff(scales, [string(covariates), string(S.id_column), string(S.group_column)], 'stable');
joined = strings(0);
u = T.Properties.UserData;
if isstruct(u) && isfield(u, 'joined'), joined = string(u.joined); end
named = arrayfun(@(c) names_exactly(pattern, c), scales);
scales = scales(~ismember(scales, joined) | named);
end

function tf = names_exactly(pattern, name)
% the pattern is the column's name, or the name between ^ and $
p = char(pattern);
tf = strcmp(p, name) || strcmp(p, ['^' char(name) '$']);
end
