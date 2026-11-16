function fams = planned_static_families(S, st, m)
%PLANNED_STATIC_FAMILIES The feature families static_analysis tests for one matrix and one measure.
%   fams = planned_static_families(S, st, m): S.static_families (a row) for
%   the matrix S.static_matrices{st} and the measure S.static_measures{m};
%   'power', the band power, which is the same for every measure and
%   matrix, only for the first of both, so that it is one family of the
%   adjustment over families. Used by static_analysis and by the count of
%   families before the tests (run_statistics).
fams = cellstr(S.static_families);
if st > 1 || m > 1, fams = setdiff(fams, {'power'}, 'stable'); end
fams = reshape(fams, 1, []);                     % a row: a 0 x 1 list made one pass of a loop with no family
end
